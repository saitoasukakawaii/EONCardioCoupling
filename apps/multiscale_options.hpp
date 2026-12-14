#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <stdexcept>
#include <string>
#include <set>

namespace eon::cardio::coupling {
inline Options multiscale_options(const YAML::Node& settings,bool periodic){
    Options o;
    if(periodic){o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;o.flow_scale_m3_s=1e-5;}
    o.parallel_models=1;o.waveform=Waveform::held;
    const auto c=settings["coupling"];
    if(!c)return o;
    if(!c.IsMap())throw std::invalid_argument("coupling settings must be a map");
    const std::set<std::string> keys={"linear_solver","abs_flow_tol_m3_s","rel_flow_tol","max_iterations","max_backtracks","gmres_restart","gmres_max_iterations","gmres_relative_tol"};
    std::set<std::string> seen;
    for(const auto& kv:c){const auto k=kv.first.as<std::string>();if(!keys.count(k)||!seen.insert(k).second)throw std::invalid_argument("Unknown or duplicate coupling option: "+k);}
    auto real=[&](const char* k,double fallback,double lo,double hi){
        if(!c[k])return fallback;
        const double x=c[k].as<double>();if(!std::isfinite(x)||x<lo||x>hi)throw std::invalid_argument(std::string("Invalid coupling option: ")+k);return x;
    };
    auto count=[&](const char* k,std::size_t fallback,std::size_t lo,std::size_t hi){
        if(!c[k])return fallback;
        const auto x=c[k].as<std::size_t>();if(x<lo||x>hi)throw std::invalid_argument(std::string("Invalid coupling option: ")+k);return x;
    };
    if(c["linear_solver"]){
        const auto name=c["linear_solver"].as<std::string>();
        if(name=="dense")o.linear_solver=LinearSolver::dense;
        else if(name=="sparse_gmres")o.linear_solver=LinearSolver::sparse_gmres;
        else throw std::invalid_argument("Unsupported multiscale coupling linear solver");
    }
    o.abs_flow_tol=real("abs_flow_tol_m3_s",o.abs_flow_tol,1e-16,1e-6);
    o.rel_flow_tol=real("rel_flow_tol",o.rel_flow_tol,0.,1e-2);
    o.max_iterations=count("max_iterations",o.max_iterations,1,100);
    o.max_backtracks=count("max_backtracks",o.max_backtracks,1,32);
    o.gmres_restart=count("gmres_restart",o.gmres_restart,1,128);
    o.gmres_max_iterations=count("gmres_max_iterations",o.gmres_max_iterations,1,2000);
    o.gmres_relative_tol=real("gmres_relative_tol",o.gmres_relative_tol,1e-14,1e-2);
    return o;
}
}
