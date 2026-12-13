#include <eonsim/fsi_element.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace eonsim;
void check(double a,double b,double tol,const char* msg){
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>tol*(1+std::abs(b)))
        throw std::runtime_error(msg);
}
int main()try{
    const Tet4Topology::Nodal<Point> xyz{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    FsiElementData multi(xyz),a(xyz),b(xyz),zero(xyz),legacy(xyz);
    for(auto* d:{&multi,&a,&b,&zero,&legacy})d->fluid={1.,.04,.1,0.,true};
    // Two different planes: outward z=-1 and y=-1.
    a.inlet_faces={{0,1,2}};a.inlet_pressure=2.5;
    b.inlet_faces={{0,1,3}};b.inlet_pressure=-.75;
    multi.inlet_faces={{0,1,2},{0,1,3}};multi.independent_face_pressures=true;
    multi.inlet_face_pressures[3]=2.5;multi.inlet_face_pressures[2]=-.75;
    multi.inlet_pressure=999.; // scalar must not leak into either face
    legacy.inlet_faces=multi.inlet_faces;legacy.inlet_pressure=2.5;
    Tet4Ale::State<double> x{},v{};
    auto z=fsi_element(zero,x),m=fsi_element(multi,x);
    for(int n=0;n<4;++n)for(int c=0;c<Tet4Ale::components;++c){
        const double exact=(c==2&&n!=3?-2.5/6.:0.)+(c==1&&n!=2?.75/6.:0.);
        check(m.residual[Tet4Ale::dof(n,c)]-z.residual[Tet4Ale::dof(n,c)],exact,1e-13,"independent signed traction");
    }
    for(int i=0;i<Tet4Ale::dofs;++i){x[i]=.013*std::sin(i+.2);v[i]=std::cos(i+.1);}
    z=fsi_element(zero,x);m=fsi_element(multi,x);auto u=fsi_element(a,x),w=fsi_element(b,x);
    for(std::size_t i=0;i<m.residual.size();++i)
        check(m.residual[i],u.residual[i]+w.residual[i]-z.residual[i],2e-12,"face superposition");
    for(std::size_t i=0;i<m.tangent.size();++i)
        check(m.tangent[i],u.tangent[i]+w.tangent[i]-z.tangent[i],2e-12,"pressure geometry tangent superposition");
    auto direct=fsi_element_action(multi,x,v);
    auto cache=fsi_prepare_action(multi,x);
    auto cached=fsi_element_action(cache,v);
    const FsiElementLinearization* caches[]{&cache,&cache};
    Tet4Ale::State<double> directions[]{v,v},results[2]{};
    fsi_element_action_batch(caches,directions,results,2);
    auto xp=x,xm=x;constexpr double h=1e-6;
    for(std::size_t i=0;i<x.size();++i){xp[i]+=h*v[i];xm[i]-=h*v[i];}
    const auto rp=fsi_element_residual(multi,xp),rm=fsi_element_residual(multi,xm);
    for(int i=0;i<Tet4Ale::dofs;++i){
        double jv=0;for(int j=0;j<Tet4Ale::dofs;++j)jv+=m.tangent[Tet4Ale::matrix(i,j)]*v[j];
        for(double actual:{direct[i],cached[i],results[0][i],results[1][i]})check(actual,jv,3e-12,"multiport matrix-free action");
        check((rp[i]-rm[i])/(2*h),jv,1e-7,"independent finite difference");
    }
    multi.inlet_face_pressures[2]=2.5;
    const auto equal=fsi_element(multi,x),old=fsi_element(legacy,x);
    if(equal.residual!=old.residual||equal.tangent!=old.tangent)
        throw std::runtime_error("equal per-face pressure must recover scalar legacy path");
    std::cout<<"independent two-face traction, Jacobian, direct/cached/batched action and scalar fallback passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
