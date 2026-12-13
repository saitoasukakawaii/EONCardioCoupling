#pragma once
#include <array>
#include <cmath>
#include <stdexcept>

namespace eon::cardio::coupling::ale {
using Point = std::array<double,3>;
using Triangle = std::array<Point,3>;
inline Point sub(const Point& a,const Point& b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
inline Point cross(const Point& a,const Point& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
inline double dot(const Point& a,const Point& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline double norm(const Point& a){return std::hypot(a[0],a[1],a[2]);}
inline void finite(const Point& a){for(double x:a)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite ALE coordinate or velocity");}
struct OrientedArea {Point vector;double area;int orientation;};
inline OrientedArea outward_area(const Triangle& x,const Point& interior){
    for(const auto& p:x)finite(p);
    finite(interior);
    auto a=cross(sub(x[1],x[0]),sub(x[2],x[0]));
    for(double& v:a)v*=.5;
    const double area=norm(a),side=dot(a,sub(interior,x[0]));
    if(!(area>0)||!std::isfinite(area)||!std::isfinite(side)||side==0.)
        throw std::invalid_argument("Degenerate ALE face or ambiguous outward orientation");
    const int sign=side<0?1:-1;
    if(sign<0)for(double& v:a)v=-v;
    return {a,area,sign};
}
// Exact directional derivative of the outward area vector. Orientation is
// locally constant on a nondegenerate, consistently oriented face.
inline Point outward_area_direction(const Triangle& x,const Point& interior,const Triangle& dx){
    const auto a=outward_area(x,interior);
    for(const auto& p:dx)finite(p);
    auto v=cross(sub(dx[1],dx[0]),sub(x[2],x[0]));
    const auto w=cross(sub(x[1],x[0]),sub(dx[2],dx[0]));
    for(int i=0;i<3;++i)v[i]=.5*a.orientation*(v[i]+w[i]);
    finite(v);return v;
}
inline Point mean(const Triangle& v){
    Point result{};for(const auto& p:v){finite(p);for(int i=0;i<3;++i)result[i]+=p[i]/3.;}
    finite(result);return result;
}
struct FaceExchange {
    double area_m2, spatial_outward_m3_s, mesh_outward_m3_s, relative_outward_m3_s;
    double be_outward_volume_m3, swept_mesh_volume_m3;
    double outward_pressure_work_j(double pressure_pa,double dt)const{
        const double work=pressure_pa*spatial_outward_m3_s*dt;
        if(!std::isfinite(pressure_pa)||!std::isfinite(dt)||dt<=0||!std::isfinite(work))
            throw std::invalid_argument("Invalid ALE pressure work");
        return work;
    }
};
// P1 velocity on a triangle, endpoint BE flux, and exact swept mesh volume
// for a straight-in-time nodal trajectory. The latter is a separate geometry
// diagnostic, not a claim that BE relative flux satisfies exact discrete GCL.
inline FaceExchange be_face_exchange(const Triangle& old_x,const Triangle& new_x,
    const Point& old_inside,const Point& new_inside,const Triangle& fluid_velocity,double dt){
    if(!std::isfinite(dt)||dt<=0.)throw std::invalid_argument("Invalid ALE interval");
    Triangle middle{},grid{};Point midpoint{};
    for(int i=0;i<3;++i){
        midpoint[i]=.5*old_inside[i]+.5*new_inside[i];
        for(int a=0;a<3;++a){middle[a][i]=.5*old_x[a][i]+.5*new_x[a][i];grid[a][i]=(new_x[a][i]-old_x[a][i])/dt;}
    }
    const auto a0=outward_area(old_x,old_inside),am=outward_area(middle,midpoint),a1=outward_area(new_x,new_inside);
    if(a0.orientation!=am.orientation||a0.orientation!=a1.orientation)
        throw std::invalid_argument("ALE face orientation changed during linear trajectory");
    const auto u=mean(fluid_velocity),w=mean(grid);
    const double spatial=dot(a1.vector,u),mesh=dot(a1.vector,w),relative=dot(a1.vector,sub(u,w));
    Point average{};for(int i=0;i<3;++i)average[i]=(a0.vector[i]+4.*am.vector[i]+a1.vector[i])/6.;
    const double swept=dt*dot(average,w),volume=dt*relative;
    for(double x:{spatial,mesh,relative,swept,volume})if(!std::isfinite(x))throw std::invalid_argument("Nonfinite ALE exchange");
    return {a1.area,spatial,mesh,relative,volume,swept};
}
} // namespace eon::cardio::coupling::ale
