#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <array>
#include <cmath>
#include <optional>
#include <set>
#include <utility>
namespace eon::cardio::coupling {
// Generic in-process bridge, NOT a particular native solver integration.
// Backend owns all field, integrator, boundary and ALE states.
struct NativePort { std::string name; int inward_sign; }; // +1 if native positive enters, -1 otherwise
struct NativeExchange { Vector volume_m3; std::optional<Vector> pressure_work_j; };
class DomainBackend {
public:
    virtual ~DomainBackend()=default;
    virtual std::unique_ptr<DomainBackend> clone()const=0;
    // External backends are serial by default; opt in only after qualification.
    virtual bool supports_parallel_trials()const noexcept{return false;}
    virtual NativeExchange advance(double t,double h,const PressureWaveform&)=0;
    virtual std::string checkpoint()const{throw std::logic_error("Backend checkpoint unsupported");}
    virtual void restore_checkpoint(const std::string&){throw std::logic_error("Backend checkpoint unsupported");}
};
class DomainAdapter final:public Model {
public:
    DomainAdapter(std::unique_ptr<DomainBackend> backend,std::vector<NativePort> ports)
        :backend_(std::move(backend)),ports_(std::move(ports)){
        std::set<std::string> names;if(!backend_||ports_.empty())throw std::invalid_argument("Invalid domain backend");
        for(const auto& p:ports_)if(p.name.empty()||!names.insert(p.name).second||(p.inward_sign!=1&&p.inward_sign!=-1))throw std::invalid_argument("Invalid native port orientation");
    }
    std::size_t port_count()const noexcept override{return ports_.size();}
    bool supports_parallel_trials()const noexcept override{return backend_->supports_parallel_trials();}
    std::unique_ptr<Model> clone()const override{
        auto m=std::make_unique<DomainAdapter>(backend_->clone(),ports_);m->last_=last_;return m;
    }
    Vector advance(double t,double h,const Vector& p)override{return advance_waveform(t,h,{p,p,Waveform::held});}
    Vector advance_waveform(double t,double h,const PressureWaveform& p)override{
        if(!std::isfinite(t)||t<0||!std::isfinite(h)||h<=0||p.start_pa.size()!=ports_.size()||p.end_pa.size()!=ports_.size())throw std::invalid_argument("Invalid native domain trial");
        for(const auto* v:{&p.start_pa,&p.end_pa})for(double x:*v)if(!std::isfinite(x))throw TrialFailure("Nonfinite native pressure");
        auto candidate=backend_->clone();if(!candidate)throw std::logic_error("Null backend clone");
        auto e=candidate->advance(t,h,p);
        if(e.volume_m3.size()!=ports_.size()||(e.pressure_work_j&&e.pressure_work_j->size()!=ports_.size()))throw std::logic_error("Native exchange length mismatch");
        for(std::size_t i=0;i<ports_.size();++i){
            e.volume_m3[i]*=ports_[i].inward_sign;if(!std::isfinite(e.volume_m3[i]))throw TrialFailure("Nonfinite native volume");
            if(e.pressure_work_j){auto& v=(*e.pressure_work_j)[i];v*=ports_[i].inward_sign;if(!std::isfinite(v))throw TrialFailure("Nonfinite native pressure work");}
        }
        auto result=e.volume_m3;backend_.swap(candidate);last_=std::move(e);return result;
    }
    const NativeExchange& last_exchange()const noexcept{return last_;}
private:
    std::unique_ptr<DomainBackend> backend_;std::vector<NativePort> ports_;NativeExchange last_;
};
// Static-pressure traction on a surface with outward unit normal. This does
// not impose velocity, wall displacement, viscous traction or energy closure.
inline std::array<double,3> pressure_traction(double p,const std::array<double,3>& n){
    const double mag=std::hypot(n[0],std::hypot(n[1],n[2]));
    if(!std::isfinite(p)||!std::isfinite(mag)||std::abs(mag-1)>1e-10)throw std::invalid_argument("Invalid pressure or unit normal");
    return {-p*n[0],-p*n[1],-p*n[2]};
}
}
