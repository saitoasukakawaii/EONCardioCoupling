#include <eoncardiocoupling/reduced_petsc.hpp>
#include <iostream>
using namespace eon::cardio::coupling;
using namespace eon::cardio::coupling::linearization;

void near(double a,double b,double tol=1e-12){
    if(!std::isfinite(a)||std::abs(a-b)>tol*(1+std::abs(b)))
        throw std::runtime_error("Matrix-free action mismatch");
}
template<class Error,class F>void reject(F&& f){
    try{f();}catch(const Error&){return;}
    throw std::runtime_error("Invalid action accepted");
}
// A full junction residual must retain a small linear correction even
// when individual base exchanges are many orders of magnitude larger.
void cancellation_residual(){
    DomainActions a,b;
    a.volume={1e12};b.volume={-1e12};
    const auto empty=[](const Vector&){return Vector{};};
    for(auto* d:{&a,&b}){
        d->A=empty;d->solve_A=empty;d->B=empty;
        d->C=[](const Vector&){return Vector{0.};};
        d->D=[](const Vector& p){return Vector{p.at(0)};};
    }
    ReducedOperator op({a,b},{{0},{0}},1);
    const Vector p{1e-8};const auto r=op.residual(op.recover(p));
    if(r.junction.size()!=1||r.junction[0]!=2e-8)
        throw std::runtime_error("Full junction residual lost a sub-ulp port increment");
}
int main()try{cancellation_residual();
    // Nonsymmetric, pivoting required, nonzero F, repeated pressure mapping,
    // a stateless component, and off-diagonal port sensitivities.
    DomainBlock a{{1.,-2.},{.5,-.4,.2},
        {{0.,2.},{3.,4.}},{{.2,1.,-.3},{.1,.5,.8}},
        {{.3,.2},{1.,-.2},{-.4,.5}},{{2.,.1,.2},{-.1,3.,.5},{.4,.1,4.}}};
    DomainBlock b{{.1},{.2,-.3},{{5.}},{{1.,2.}},{{.4},{.5}},{{2.,.2},{.3,2.}}};
    DomainBlock c{{},{.1,-.2},{},{},{{},{}},{{2.,.2},{.1,3.}}};
    std::vector<DomainBlock> blocks{a,b,c};
    std::vector<std::vector<std::size_t>> map{{1,0,1},{0,1},{0,1}};
    std::vector<DomainActions> actions;
    for(const auto& block:blocks)actions.push_back(make_dense_actions(block));
    ReducedOperator op(actions,map,2);
    // In a non-PETSc build the public API exists and fails closed.
    if(!reduced_petsc_available())reject<std::invalid_argument>([&]{solve_reduced_petsc(op);});
    // Explicit condensation is the previously qualified independent path.
    Matrix J(2,Vector(2));Vector rhs(2);
    for(std::size_t k=0;k<blocks.size();++k){
        auto d=condense(blocks[k]);
        for(std::size_t i=0;i<map[k].size();++i){
            rhs[map[k][i]]-=d.g[i];
            for(std::size_t j=0;j<map[k].size();++j)
                J[map[k][i]][map[k][j]]+=d.J[i][j];
        }
    }
    for(const Vector x: {Vector{1.,0.},Vector{0.,1.},Vector{-.3,2.1}}){
        auto y=op.apply(x);
        for(std::size_t i=0;i<2;++i){
            near(op.rhs()[i],rhs[i]);
            near(y[i],J[i][0]*x[0]+J[i][1]*x[1]);
        }
    }
    const auto oracle=solve_condensed(blocks,map,2);
    const auto recovered=op.recover(oracle.pressure_pa);
    for(std::size_t k=0;k<blocks.size();++k)
        for(std::size_t i=0;i<recovered.state[k].size();++i)
            near(recovered.state[k][i],oracle.state[k][i]);
    const auto r=op.residual(recovered);
    for(auto x:r.junction)near(x,0.);
    for(const auto& v:r.internal)for(auto x:v)near(x,0.);
    auto bad_correction=recovered;bad_correction.state[0][0]+=1.;
    const auto bad_r=op.residual(bad_correction);
    near(bad_r.internal[0][1],3.);
    reject<std::invalid_argument>([&]{op.apply({1.});});
    reject<TrialFailure>([&]{op.apply({1.,std::numeric_limits<double>::infinity()});});
    reject<std::invalid_argument>([&]{ReducedOperator wrong(actions,{{1,0,2},{0,1},{0,1}},2);});
    auto bad=actions;bad[0].solve_A=[](const Vector& v){return Vector(v.size());};
    reject<TrialFailure>([&]{ReducedOperator wrong(bad,map,2);});
    bad=actions;bad[0].D=[](const Vector&){return Vector{0.};};
    ReducedOperator wrong(bad,map,2);
    reject<std::invalid_argument>([&]{wrong.apply({1.,2.});});
    // 2048 junctions; callbacks only, no dense internal matrices, no
    // globally assembled interface. Independently compute a ring stencil.
    constexpr std::size_t n=2048;
    std::size_t calls=0;
    auto scalar=[&calls](const Vector& v){++calls;return Vector{v[0]};};
    DomainActions edge{{0.},{0.,0.},scalar,scalar,
        [](const Vector& v){return Vector{v[0]-v[1]};},
        [](const Vector& v){return Vector{v[0],-v[0]};},
        [](const Vector& v){return Vector{3.*v[0],3.*v[1]};}};
    std::vector<DomainActions> ring(n,edge);
    std::vector<std::vector<std::size_t>> ringmap;
    Vector x(n);
    for(std::size_t i=0;i<n;++i){ringmap.push_back({i,(i+1)%n});x[i]=double(i%17)-8.;}
    ReducedOperator big(std::move(ring),std::move(ringmap),n);
    calls=0;auto y=big.apply(x);
    if(calls!=2*n)throw std::runtime_error("Unexpected internal solve/action count");
    for(std::size_t i=0;i<n;++i)near(y[i],4.*x[i]+x[(i+n-1)%n]+x[(i+1)%n]);
    std::cout<<"Reduced products, full correction/residual, callback errors and 2048-junction action passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
