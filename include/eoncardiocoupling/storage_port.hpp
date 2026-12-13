#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <cmath>
#include <utility>

namespace eon::cardio::coupling {
// Exact pressure-driven reduction of the simple native EONCardio0D
// storage law P = E(t)(V-V0), without artificial series resistance.
// Native units for constructor E and V: mmHg/mL and mL.
// This model is not a replacement for arbitrary native cardiac mechanics.
enum class StorageActivation { passive, liang_atrium, liang_ventricle };
class PressureStorage final : public Model {
public:
    PressureStorage(double ep,double ea,double v0,double vinit,double hr,
                    StorageActivation activation)
      : ep_(ep),ea_(ea),v0_(v0),volume_(vinit),initial_(vinit),hr_(hr),activation_(activation) {
        if(!std::isfinite(ep_)||ep_<=0||!std::isfinite(ea_)||ea_<0||
           !std::isfinite(v0_)||!std::isfinite(volume_)||volume_<0||
           !std::isfinite(hr_)||hr_<=0||
           (activation_!=StorageActivation::passive&&activation_!=StorageActivation::liang_atrium&&activation_!=StorageActivation::liang_ventricle))
            throw std::invalid_argument("Invalid pressure-driven storage parameters");
        pressure_=pressure(0.,volume_);
    }
    std::size_t port_count() const noexcept override {return 1;}
    std::unique_ptr<Model> clone() const override {return std::make_unique<PressureStorage>(*this);}
    double pressure_pa() const noexcept{return pressure_;}
    double volume_m3() const noexcept{return volume_*m3_per_ml;}
    double storage_change_m3() const noexcept{return (volume_-initial_)*m3_per_ml;}
    double time_s() const noexcept{return time_;}
    Vector advance(double t,double h,const Vector& p) override {
        if(t!=time_||!std::isfinite(h)||h<=0||!std::isfinite(t+h)||t+h<=t||p.size()!=1||!std::isfinite(p[0]))
            throw std::invalid_argument("Invalid direct storage trial");
        const double next=v0_+(p[0]/pa_per_mmhg)/elastance(t+h);
        if(!std::isfinite(next)||next<0)throw TrialFailure("Direct storage trial negative/nonfinite volume");
        const double exchanged=(next-volume_)*m3_per_ml;
        if(!std::isfinite(exchanged))throw TrialFailure("Direct storage nonfinite exchange");
        volume_=next;pressure_=p[0];time_=t+h;
        return {exchanged};
    }
    Matrix volume_jacobian(double t,double h,const PressureWaveform& p) const override {
        if(t!=time_||!std::isfinite(h)||h<=0||!std::isfinite(t+h)||t+h<=t||p.end_pa.size()!=1||p.start_pa.size()!=1)
            throw std::invalid_argument("Invalid direct storage tangent");
        return {{m3_per_ml/(pa_per_mmhg*elastance(t+h))}};
    }
private:
    double ep_,ea_,v0_,volume_,initial_,hr_,time_=0.,pressure_=0.;
    StorageActivation activation_;
    double elastance(double t) const {
        if(activation_==StorageActivation::passive)return ep_;
        // Liang 2014 timing, matching native Network::elastance at
        // the pinned adapter source; a native BE regression checks the law.
        constexpr double pi=3.14159265358979323846;
        const double T=60/hr_, x=std::fmod(t,T);
        const double tv=.714*(-.33*T*T+.69*T+.029),ta=.6*tv;
        const double tau=(30.2*std::exp(-hr_/81.2)+31.4)*.001;
        if(!(tv>0&&tv<T&&2*ta<T&&ta+.05<T))
            throw std::invalid_argument("Invalid Liang activation timing");
        double a=0.;
        if(activation_==StorageActivation::liang_atrium){
            double age=x-(T-ta-.05);if(age<0)age+=T;
            if(age<2*ta)a=.5*(1-std::cos(pi*age/ta));
        }else if(x<=tv){
            const double angle=pi*x/tv;
            a=.5*(1-std::cos(angle))+std::exp(-(T-tv)/tau)*std::cos(angle/2);
        }else a=std::exp(-(x-tv)/tau);
        const double E=ep_+ea_*a;
        if(!std::isfinite(E)||E<=0)throw TrialFailure("Invalid direct storage elastance");
        return E;
    }
    double pressure(double t,double v) const {
        const double p=pa_per_mmhg*elastance(t)*(v-v0_);
        if(!std::isfinite(p))throw std::invalid_argument("Nonfinite direct storage initial pressure");
        return p;
    }
};
}
