#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

namespace eon::cardio::coupling::detail {
using Sparse=std::vector<std::map<std::size_t,double>>;

// Factor once, apply many times during one linear Newton solve. Scaled partial
// pivoting is required because the interface matrix need not be symmetric.
class SmallLU {
    Matrix lu_;
    std::vector<std::size_t> pivots_;
public:
    explicit SmallLU(Matrix a):lu_(std::move(a)),pivots_(lu_.size()){
        const auto n=lu_.size();Vector scale(n);
        if(!n)throw std::invalid_argument("Empty Schur factor");
        for(std::size_t i=0;i<n;++i){
            if(lu_[i].size()!=n)throw std::invalid_argument("Nonsquare Schur factor");
            for(double x:lu_[i]){
                if(!std::isfinite(x))throw TrialFailure("Nonfinite Schur factor");
                scale[i]=std::max(scale[i],std::abs(x));
            }
            if(scale[i]==0.)throw TrialFailure("Zero Schur factor row");
        }
        for(std::size_t k=0;k<n;++k){
            auto p=k;
            for(std::size_t i=k+1;i<n;++i)
                if(std::abs(lu_[i][k])/scale[i]>std::abs(lu_[p][k])/scale[p])p=i;
            if(!(std::abs(lu_[p][k])>32*std::numeric_limits<double>::epsilon()*scale[p]))
                throw TrialFailure("Singular interface Schur block; inspect reference and retained set");
            pivots_[k]=p;std::swap(lu_[k],lu_[p]);std::swap(scale[k],scale[p]);
            for(std::size_t i=k+1;i<n;++i){
                lu_[i][k]/=lu_[k][k];
                for(std::size_t j=k+1;j<n;++j)lu_[i][j]-=lu_[i][k]*lu_[k][j];
            }
        }
        for(const auto& row:lu_)for(double x:row)
            if(!std::isfinite(x))throw TrialFailure("Nonfinite interface Schur factorization");
    }
    Vector solve(Vector b) const {
        const auto n=lu_.size();
        if(b.size()!=n)throw std::invalid_argument("Schur solve shape mismatch");
        // Apply the full pivot permutation, then forward/back substitution.
        for(std::size_t k=0;k<n;++k)std::swap(b[k],b[pivots_[k]]);
        for(std::size_t i=0;i<n;++i)
            for(std::size_t k=0;k<i;++k)b[i]-=lu_[i][k]*b[k];
        for(std::size_t i=n;i-->0;){
            for(std::size_t k=i+1;k<n;++k)b[i]-=lu_[i][k]*b[k];
            b[i]/=lu_[i][i];
            if(!std::isfinite(b[i]))throw TrialFailure("Nonfinite Schur correction");
        }
        return b;
    }
};

// P = [D B; C A_cc], where D is a graph-partitioned block diagonal
// approximation of A_ii. S = A_cc - C D^-1 B. All cross-interface entries
// and all entries within each eliminated block survive. The original A is
// never modified; only cross-eliminated-block entries are omitted from P.
// Retained block is explicitly bounded; no silent fallback or regularization.
class InterfaceSchur {
    struct Block {
        std::vector<std::size_t> nodes;
        SmallLU lu;
        std::map<std::size_t,Vector> inverse_B,C;
        Block(std::vector<std::size_t> n,Matrix a):nodes(std::move(n)),lu(std::move(a)){}
    };
    std::size_t n_,dropped_=0;
    std::vector<std::size_t> retained_;
    std::vector<Block> blocks_;
    std::unique_ptr<SmallLU> coarse_;
    static double inner(const Vector& a,const Vector& b){
        double v=0.;for(std::size_t k=0;k<a.size();++k)v+=a[k]*b[k];return v;
    }
public:
    static void validate(std::size_t n,const Options& o){
        if(o.schur_retained_junctions.empty()||o.schur_retained_junctions.size()>=n||
           !o.schur_max_retained||o.schur_max_retained>1024||
           o.schur_retained_junctions.size()>o.schur_max_retained||
           !o.schur_interior_block_size||o.schur_interior_block_size>128)
            throw std::invalid_argument("Invalid interface Schur partition or factor size limit");
        std::vector<bool> used(n,false);
        for(auto i:o.schur_retained_junctions){
            if(i>=n||used[i])throw std::invalid_argument("Duplicate or invalid retained junction");
            used[i]=true;
        }
    }
    InterfaceSchur(const Sparse& A,const Options& o):n_(A.size()),retained_(o.schur_retained_junctions){
        validate(n_,o);const auto m=retained_.size(),none=std::numeric_limits<std::size_t>::max();
        std::vector<std::size_t> coarse_position(n_,none),block(n_,none),position(n_,none);
        for(std::size_t j=0;j<m;++j)coarse_position[retained_[j]]=j;
        // Undirected support graph, independent of coefficient signs. Sorted
        // adjacency and seed indices make the bounded partition reproducible.
        std::vector<std::vector<std::size_t>> graph(n_);
        for(std::size_t i=0;i<n_;++i)for(const auto& [j,a]:A[i]){
            if(j>=n_||!std::isfinite(a))throw TrialFailure("Invalid interface Schur matrix entry");
            if(a!=0.&&i!=j&&coarse_position[i]==none&&coarse_position[j]==none){
                graph[i].push_back(j);graph[j].push_back(i);
            }
        }
        for(auto& g:graph){std::sort(g.begin(),g.end());g.erase(std::unique(g.begin(),g.end()),g.end());}
        std::vector<std::vector<std::size_t>> groups;
        for(std::size_t i=0;i<n_;++i){
            if(coarse_position[i]!=none||block[i]!=none)continue;
            const auto id=groups.size();groups.push_back({i});auto& g=groups.back();block[i]=id;position[i]=0;
            for(std::size_t k=0;k<g.size()&&g.size()<o.schur_interior_block_size;++k)
                for(auto j:graph[g[k]])if(block[j]==none){
                    block[j]=id;position[j]=g.size();g.push_back(j);
                    if(g.size()==o.schur_interior_block_size)break;
                }
        }
        Matrix S(m,Vector(m,0.));
        for(std::size_t k=0;k<m;++k)
            for(auto [j,a]:A[retained_[k]])if(coarse_position[j]!=none)S[k][coarse_position[j]]=a;
        blocks_.reserve(groups.size());
        for(std::size_t g=0;g<groups.size();++g){
            const auto& nodes=groups[g];const auto b=nodes.size();
            Matrix D(b,Vector(b,0.));std::map<std::size_t,Vector> B,C;
            for(std::size_t k=0;k<b;++k)for(auto [j,a]:A[nodes[k]]){
                if(a==0.)continue;
                if(coarse_position[j]!=none)B.try_emplace(coarse_position[j],b,0.).first->second[k]=a;
                else if(block[j]==g)D[k][position[j]]=a;
                else ++dropped_;
            }
            // Gather C below in a single scan of all coarse rows, rather
            // than scanning those rows for every eliminated block.
            blocks_.emplace_back(nodes,std::move(D));
            auto& item=blocks_.back();
            for(auto& [j,v]:B)item.inverse_B.emplace(j,item.lu.solve(std::move(v)));
        }
        for(std::size_t k=0;k<m;++k)for(auto [j,a]:A[retained_[k]]){
            if(a==0.||coarse_position[j]!=none)continue;
            auto& b=blocks_.at(block[j]);
            b.C.try_emplace(k,b.nodes.size(),0.).first->second[position[j]]=a;
        }
        for(const auto& b:blocks_)for(const auto& [i,c]:b.C)
            for(const auto& [j,db]:b.inverse_B)S[i][j]-=inner(c,db);
        coarse_=std::make_unique<SmallLU>(std::move(S));
    }
    std::size_t block_count()const noexcept{return blocks_.size();}
    std::size_t dropped_entries()const noexcept{return dropped_;}
    Vector apply(const Vector& b) const {
        if(b.size()!=n_)throw std::invalid_argument("Interface Schur input size mismatch");
        for(double x:b)if(!std::isfinite(x))throw TrialFailure("Nonfinite interface Schur RHS");
        Vector x(n_),rhs(retained_.size());
        for(std::size_t k=0;k<retained_.size();++k)rhs[k]=b[retained_[k]];
        for(const auto& g:blocks_){
            Vector z;z.reserve(g.nodes.size());for(auto i:g.nodes)z.push_back(b[i]);
            z=g.lu.solve(std::move(z));
            for(const auto& [j,c]:g.C)rhs[j]-=inner(c,z);
            for(std::size_t i=0;i<g.nodes.size();++i)x[g.nodes[i]]=z[i];
        }
        const auto y=coarse_->solve(std::move(rhs));
        for(std::size_t k=0;k<retained_.size();++k)x[retained_[k]]=y[k];
        for(const auto& g:blocks_)for(const auto& [j,db]:g.inverse_B)
            for(std::size_t i=0;i<g.nodes.size();++i)x[g.nodes[i]]-=db[i]*y[j];
        for(double v:x)if(!std::isfinite(v))throw TrialFailure("Nonfinite interface Schur application");
        return x;
    }
};
} // namespace eon::cardio::coupling::detail
