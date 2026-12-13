#include <eoncardiocoupling/ale_face.hpp>
#include <algorithm>
#include <iostream>
using namespace eon::cardio::coupling::ale;
void near(double a,double b,double tolerance,const char* msg){if(!std::isfinite(a)||std::abs(a-b)>tolerance*(1+std::abs(b)))throw std::runtime_error(msg);}
using Tet=std::array<Point,4>;
double volume(const Tet& x){return dot(sub(x[1],x[0]),cross(sub(x[2],x[0]),sub(x[3],x[0])))/6.;}
int main()try{
    const Triangle old{{{0,0,0},{1,0,0},{0,1,0}}};
    Triangle expanded{{{0,0,0},{2,0,0},{0,3,0}}},u{{{0,0,-1},{0,0,-2},{0,0,-3}}};
    auto a=be_face_exchange(old,expanded,{0,0,1},{0,0,1},u,.5);
    near(a.area_m2,3,1e-14,"current area");near(a.spatial_outward_m3_s,6,1e-14,"P1 fluid flux");
    near(a.mesh_outward_m3_s,0,0,"fixed normal mesh flux");near(a.relative_outward_m3_s,6,1e-14,"relative flow");
    near(a.be_outward_volume_m3,3,1e-14,"BE volume");near(a.outward_pressure_work_j(2,.5),6,1e-14,"pressure work");
    Triangle translated=old;for(auto& p:translated)p[2]+=.25;
    Triangle moving{{{0,0,.5},{0,0,.5},{0,0,.5}}};
    auto b=be_face_exchange(old,translated,{0,0,1},{0,0,1.25},moving,.5);
    near(b.spatial_outward_m3_s,-.25,1e-14,"moving material flux");
    near(b.mesh_outward_m3_s,-.25,1e-14,"normal grid flux");near(b.relative_outward_m3_s,0,0,"co-moving zero transport");
    near(b.swept_mesh_volume_m3,-.125,1e-14,"signed swept volume");near(b.outward_pressure_work_j(2,.5),-.25,1e-14,"material work not relative work");
    const Triangle direction{{{.1,.2,-.3},{-.4,.6,.5},{.2,-.7,.1}}};
    const Point inside{0.,0.,1.};
    auto ap=expanded,am=expanded;
    constexpr double eps=1e-5;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){ap[i][j]+=eps*direction[i][j];am[i][j]-=eps*direction[i][j];}
    const auto derivative=outward_area_direction(expanded,inside,direction);
    const auto plus=outward_area(ap,inside),minus=outward_area(am,inside);
    for(int j=0;j<3;++j)near(derivative[j],(plus.vector[j]-minus.vector[j])/(2*eps),1e-10,"area geometric directional derivative");
    auto flipped=expanded,flipped_direction=direction;
    std::swap(flipped[0],flipped[1]);std::swap(flipped_direction[0],flipped_direction[1]);
    const auto reversed_derivative=outward_area_direction(flipped,inside,flipped_direction);
    for(int j=0;j<3;++j)near(derivative[j],reversed_derivative[j],1e-14,"area derivative orientation invariance");
    // Independent centered arbitrary motion, including normal transport,
    // varying endpoint velocity, old geometry and dt.
    const Triangle d_old{{{.1,-.2,.05},{.03,.1,-.07},{-.1,.08,.1}}};
    const Triangle d_vel{{{.2,.4,.1},{.3,-.1,.6},{-.5,.2,.2}}};
    const double dt=.5,d_dt=.03;
    const auto analytic=be_face_exchange_direction(old,translated,{0,0,1},{0,0,1.25},moving,dt,
        d_old,direction,d_vel,d_dt);
    auto shifted=[](Triangle a,const Triangle& d,double h){for(int i=0;i<3;++i)for(int j=0;j<3;++j)a[i][j]+=h*d[i][j];return a;};
    const auto ep=be_face_exchange(shifted(old,d_old,eps),shifted(translated,direction,eps),
        {0,0,1},{0,0,1.25},shifted(moving,d_vel,eps),dt+eps*d_dt);
    const auto em=be_face_exchange(shifted(old,d_old,-eps),shifted(translated,direction,-eps),
        {0,0,1},{0,0,1.25},shifted(moving,d_vel,-eps),dt-eps*d_dt);
    near(analytic.area_m2,(ep.area_m2-em.area_m2)/(2*eps),1e-9,"arbitrary ALE area tangent");
    near(analytic.spatial_outward_m3_s,(ep.spatial_outward_m3_s-em.spatial_outward_m3_s)/(2*eps),1e-9,"spatial flux tangent");
    near(analytic.mesh_outward_m3_s,(ep.mesh_outward_m3_s-em.mesh_outward_m3_s)/(2*eps),1e-9,"mesh flux tangent");
    near(analytic.relative_outward_m3_s,(ep.relative_outward_m3_s-em.relative_outward_m3_s)/(2*eps),1e-9,"relative flux tangent");
    near(analytic.be_outward_volume_m3,(ep.be_outward_volume_m3-em.be_outward_volume_m3)/(2*eps),1e-9,"BE volume tangent");
    near(analytic.swept_mesh_volume_m3,(ep.swept_mesh_volume_m3-em.swept_mesh_volume_m3)/(2*eps),1e-9,"swept geometry tangent");
    const Tet x{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}},y{{{.1,-.2,.3},{1.6,.1,.2},{.2,1.3,.4},{.3,-.1,1.4}}};
    double swept=0;
    for(int opposite=0;opposite<4;++opposite){Triangle f0{},f1{},v{};int k=0;
        for(int i=0;i<4;++i)if(i!=opposite){f0[k]=x[i];f1[k]=y[i];++k;}
        auto f=be_face_exchange(f0,f1,x[opposite],y[opposite],v,.25);
        swept+=f.swept_mesh_volume_m3;
        std::swap(f0[0],f0[1]);std::swap(f1[0],f1[1]);
        auto reversed=be_face_exchange(f0,f1,x[opposite],y[opposite],v,.25);
        near(f.swept_mesh_volume_m3,reversed.swept_mesh_volume_m3,1e-14,"orientation invariant");
    }
    near(swept,volume(y)-volume(x),1e-14,"exact linear-trajectory geometric conservation");
    bool refused=false;try{be_face_exchange(old,old,{0,0,0},{0,0,1},u,.5);}catch(const std::invalid_argument&){refused=true;}
    if(!refused)throw std::runtime_error("degenerate orientation accepted");
    refused=false;try{be_face_exchange(old,old,{0,0,1},{0,0,1},u,0.);}catch(const std::invalid_argument&){refused=true;}
    if(!refused)throw std::runtime_error("zero interval accepted");
    std::cout<<"ALE fixed-normal area, relative flux, material work, swept-volume GCL and orientation passed; GCL residual="<<swept-(volume(y)-volume(x))<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
