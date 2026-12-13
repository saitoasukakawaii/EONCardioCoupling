#include <eoncardiocoupling/reference_models.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
using namespace eon::cardio::coupling;
namespace {
struct Case {double dt=.001,duration=3,period=.8;std::size_t cells=30;};
Case read_case(const char* path){
    std::ifstream in(path);if(!in)throw std::runtime_error("Cannot open case file");std::string magic;int version;
    if(!(in>>magic>>version)||magic!="EONCASE"||version!=1)throw std::invalid_argument("Unsupported case schema");
    Case c;std::map<std::string,double> vals;std::string key;double value;
    while(in>>key){if(!(in>>value)||!std::isfinite(value)||value<=0||!vals.emplace(key,value).second)throw std::invalid_argument("Invalid or duplicate case value");}
    if(!in.eof()||vals.size()!=4||!vals.count("dt_s")||!vals.count("duration_s")||!vals.count("period_s")||!vals.count("cells"))throw std::invalid_argument("Missing or unknown case key");
    c.dt=vals.at("dt_s");c.duration=vals.at("duration_s");c.period=vals.at("period_s");value=vals.at("cells");
    if(value<2||value>100000||std::floor(value)!=value||c.dt>c.duration||c.duration/c.dt>10000000)throw std::invalid_argument("Case bounds invalid");c.cells=static_cast<std::size_t>(value);return c;
}
Coupler make(const Case& c){
    std::vector<std::unique_ptr<Model>> m;
    // Simplified single pump; not a calibrated human heart or circulation.
    m.push_back(std::make_unique<Chamber>(3e7,2e7,2e7,1.8e8,c.period,110e-6,15e-6,0,true));
    m.push_back(std::make_unique<LinearTube>(.3,3e-4,1060,5,c.cells,7000));
    m.push_back(std::make_unique<Chamber>(5e7,9e7,2e7,2e7,c.period,250e-6));
    m.push_back(std::make_unique<LinearTube>(.3,5e-4,1060,2.5,c.cells,3000));
    return Coupler(std::move(m),{{"aortic",{{0,1},{1,0}},7000},{"arterial_bed",{{1,1},{2,0}},7000},
        {"venous_bed",{{2,1},{3,0}},3000},{"venous_return",{{3,1},{0,0}},3000}});
}
void row(const Coupler& c,const StepReport& r){
    std::cout<<r.end_s;for(double p:r.pressure_pa)std::cout<<','<<p;
    for(std::size_t i:{0,2})std::cout<<','<<dynamic_cast<const Chamber&>(c.model(i)).volume_m3();
    for(std::size_t i:{1,3})std::cout<<','<<dynamic_cast<const LinearTube&>(c.model(i)).storage_change_m3();
    for(const auto& v:r.inward_volume_m3)for(double x:v)std::cout<<','<<x;
    std::cout<<'\n';
}
}
int main(int argc,char** argv)try{
    if(argc<2||argc>4)throw std::invalid_argument("usage: eon-closed-loop case [save_checkpoint|-] [load_checkpoint]");
    auto cfg=read_case(argv[1]);auto c=make(cfg);Options o;o.abs_flow_tol=1e-14;o.rel_flow_tol=1e-10;o.linear_solver=LinearSolver::sparse_gmres;
    if(argc==4){std::ifstream f(argv[3]);c.load_checkpoint(f);}
    std::cout<<std::setprecision(17)<<"time_s,p_aortic_pa,p_arterial_bed_pa,p_venous_bed_pa,p_venous_return_pa,pump_m3,bed_m3,artery_change_m3,vein_change_m3,pump_in_m3,pump_out_m3,artery_in_m3,artery_out_m3,bed_in_m3,bed_out_m3,vein_in_m3,vein_out_m3\n";
    while(c.time_s()<cfg.duration){double remain=cfg.duration-c.time_s();double h=remain<=cfg.dt*(1+1e-9)?remain:cfg.dt;if(h<=1e-13*cfg.dt)break;auto r=c.step_with_retry(h,h/32,o);row(c,r);}
    if(argc>=3&&std::string(argv[2])!="-"){std::ofstream f(argv[2]);c.save_checkpoint(f);}
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
