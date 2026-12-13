#include <eoncardiocoupling/linearization.hpp>
#include <iostream>
using namespace eon::cardio::coupling;
using namespace eon::cardio::coupling::linearization;
void near(double a,double b,double tol,const char* msg){
    if(!std::isfinite(a)||std::abs(a-b)>tol*(1+std::abs(b)))throw std::runtime_error(msg);
}
// Independently assemble the complete block equations, including repeated
// local ports mapped to a single global pressure. Use Gauss-Jordan rather
// than the implementation's LU/Schur elimination.
Vector oracle(const std::vector<DomainBlock>& d,const std::vector<std::vector<std::size_t>>& map,std::size_t nj){
    std::size_t n=nj;for(const auto& b:d)n+=b.residual.size();
    Matrix a(n,Vector(n+1));std::size_t off=nj;
    for(std::size_t k=0;k<d.size();++k){
        const auto& b=d[k];const auto& p=map[k];const auto ni=b.residual.size();
        for(std::size_t i=0;i<ni;++i){
            a[off+i][n]=-b.residual[i];
            for(std::size_t j=0;j<ni;++j)a[off+i][off+j]=b.A[i][j];
            for(std::size_t j=0;j<p.size();++j)a[off+i][p[j]]+=b.B[i][j];
        }
        for(std::size_t i=0;i<p.size();++i){
            a[p[i]][n]-=b.volume[i];
            for(std::size_t j=0;j<ni;++j)a[p[i]][off+j]+=b.C[i][j];
            for(std::size_t j=0;j<p.size();++j)a[p[i]][p[j]]+=b.D[i][j];
        }
        off+=ni;
    }
    for(std::size_t i=0;i<n;++i){
        auto p=i;for(std::size_t k=i+1;k<n;++k)if(std::abs(a[k][i])>std::abs(a[p][i]))p=k;
        std::swap(a[p],a[i]);const double q=a[i][i];
        if(std::abs(q)<1e-14)throw std::runtime_error("Independent oracle singular");
        for(std::size_t j=i;j<=n;++j)a[i][j]/=q;
        for(std::size_t k=0;k<n;++k)if(k!=i){
            const auto f=a[k][i];for(std::size_t j=i;j<=n;++j)a[k][j]-=f*a[i][j];
        }
    }
    Vector x(n);for(std::size_t i=0;i<n;++i)x[i]=a[i][n];return x;
}
int main()try{
    DomainBlock a{{1.,-2.},{.5,-.4,.2},
        {{0.,2.},{3.,4.}},{{.2,1.,-.3},{.1,.5,.8}},
        {{.3,.2},{1.,-.2},{-.4,.5}},{{2.,.1,.2},{-.1,3.,.5},{.4,.1,4.}}};
    DomainBlock b{{.1},{.2,-.3},{{5.}},{{1.,2.}},{{.4},{.5}},{{2.,.2},{.3,2.}}};
    DomainBlock c{{},{.1,-.2},{},{},{{},{}},{{2.,.2},{.1,3.}}};
    std::vector<DomainBlock> domains{a,b,c};
    std::vector<std::vector<std::size_t>> map{{1,0,1},{0,1},{0,1}};
    const auto expected=oracle(domains,map,2);
    const auto got=solve_condensed(domains,map,2);
    Vector flat=got.pressure_pa;for(const auto& x:got.state)flat.insert(flat.end(),x.begin(),x.end());
    for(std::size_t i=0;i<flat.size();++i)near(flat[i],expected[i],2e-14,"condensed vs full monolithic equations");
    bool refused=false;try{auto wrong=a;wrong.B.pop_back();condense(wrong);}catch(const std::invalid_argument&){refused=true;}
    if(!refused)throw std::runtime_error("Bad domain shape accepted");
    refused=false;try{auto wrong=a;wrong.A={{1.,2.},{2.,4.}};condense(wrong);}catch(const TrialFailure&){refused=true;}
    if(!refused)throw std::runtime_error("Singular internal block accepted");
    refused=false;try{solve_condensed(domains,{{1,0,2},{0,1},{0,1}},2);}catch(const std::invalid_argument&){refused=true;}
    if(!refused)throw std::runtime_error("Invalid junction map accepted");
    std::cout<<"nonzero residual block elimination, repeated ports, stateless domain, independent full matrix and rejection tests passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
