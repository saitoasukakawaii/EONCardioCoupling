#include <eoncardiocoupling/reference_models.hpp>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <iomanip>
#include <locale>
#include <limits>

namespace eon::cardio::coupling {
namespace {
bool pos(double x) { return std::isfinite(x) && x > 0; }
void input(double t,double h,const Vector& p,std::size_t n) {
    if (!std::isfinite(t) || t<0 || !pos(h) || p.size()!=n)
        throw std::invalid_argument("Invalid reference model step");
    for(double v:p) if(!std::isfinite(v)) throw TrialFailure("Nonfinite boundary pressure");
}
void check(double x) { if(!std::isfinite(x)) throw TrialFailure("Nonfinite reference model state"); }
void wave_input(double t,double h,const PressureWaveform& w,std::size_t n){input(t,h,w.start_pa,n);input(t,h,w.end_pa,n);}
// Stable exponential integrals of a linear pressure ramp.
Vector phi(double x){
    if(x<0.05){Vector result(3);for(int k=1;k<=3;++k){double term=1;for(int j=2;j<=k;++j)term/=j;double sum=term;
        for(int j=1;j<=18;++j){term*=-x/(k+j);sum+=term;}result[k-1]=sum;}return result;}
    const double a=-std::expm1(-x)/x,b=(1-a)/x;return {a,b,(.5-b)/x};
}
std::string pack(const char* type,const Vector& config,const Vector& state){
    std::ostringstream s;s.imbue(std::locale::classic());s<<type<<" 1 "<<std::setprecision(std::numeric_limits<double>::max_digits10);
    for(double x:config)s<<x<<' ';
    for(double x:state)s<<x<<' ';
    return s.str();
}
Vector unpack(const std::string& payload,const char* type,const Vector& config,std::size_t n){
    std::istringstream s(payload);s.imbue(std::locale::classic());std::string tag;int version;
    if(!(s>>tag>>version)||tag!=type||version!=1)throw std::invalid_argument("Model checkpoint type/version mismatch");
    for(double expected:config){double v;if(!(s>>v)||v!=expected)throw std::invalid_argument("Model checkpoint configuration mismatch");}
    Vector state(n);for(double& v:state)if(!(s>>v)||!std::isfinite(v))throw std::invalid_argument("Invalid model checkpoint state");
    s>>std::ws;if(!s.eof())throw std::invalid_argument("Trailing model checkpoint data");return state;
}
}
Resistor::Resistor(double r,double p):r_(r),reservoir_(p) {
    if(!pos(r_)||!std::isfinite(p)) throw std::invalid_argument("Invalid resistor parameters");
}
Vector Resistor::advance(double t,double h,const Vector& p) {
    input(t,h,p,1); const double v=h*((p[0]-reservoir_)/r_);
    check(v); check(reservoir_volume_+v); reservoir_volume_+=v; return {v};
}
Vector Resistor::advance_waveform(double t,double h,const PressureWaveform& p){wave_input(t,h,p,1);return advance(t,h,{p.kind==Waveform::linear?.5*p.start_pa[0]+.5*p.end_pa[0]:p.end_pa[0]});}
Matrix Resistor::volume_jacobian(double,double h,const PressureWaveform& p)const{return {{h/r_*(p.kind==Waveform::linear?.5:1.)}};}
std::string Resistor::checkpoint()const{return pack("R",{r_,reservoir_},{reservoir_volume_});}
void Resistor::restore_checkpoint(const std::string& s){reservoir_volume_=unpack(s,"R",{r_,reservoir_},1)[0];}
Windkessel::Windkessel(double rp,double c,double rd,double distal,double initial)
    :rp_(rp),c_(c),rd_(rd),distal_(distal),initial_(initial),pressure_(initial) {
    if(!pos(rp_)||!pos(c_)||!pos(rd_)||!std::isfinite(distal_)||!std::isfinite(initial_))
        throw std::invalid_argument("Invalid Windkessel parameters");
}
Vector Windkessel::advance(double t,double h,const Vector& p) {
    input(t,h,p,1);
    const double a=c_/h,b=1/rp_,d=1/rd_;
    const double next=(a*pressure_+b*p[0]+d*distal_)/(a+b+d);
    const double in=h*((p[0]-next)/rp_),out=h*((next-distal_)/rd_);
    check(next);check(in);check(out);check(reservoir_volume_+out);
    pressure_=next; reservoir_volume_+=out;return {in};
}
Vector Windkessel::advance_waveform(double t,double h,const PressureWaveform& w){
    wave_input(t,h,w,1);if(w.kind==Waveform::held)return advance(t,h,w.end_pa);
    const double a=1/(rp_*c_),b=1/(rd_*c_),k=a+b;
    const double start=w.start_pa[0],delta=w.end_pa[0]-start,g=a*(start-pressure_)+b*(distal_-pressure_);
    const auto f=phi(k*h);
    const double next=pressure_+g*h*f[0]+a*delta*h*f[1];
    // Integrate pressure offset rather than subtracting large absolute terms.
    const double offset=g*h*h*f[1]+a*delta*h*h*f[2];
    const double in=(h*(start-pressure_+.5*delta)-offset)/rp_;
    const double out=(h*(pressure_-distal_)+offset)/rd_;
    check(next);check(in);check(out);check(reservoir_volume_+out);
    pressure_=next;reservoir_volume_+=out;return {in};
}
Matrix Windkessel::volume_jacobian(double,double h,const PressureWaveform& w)const{
    if(w.kind==Waveform::held)return {{h/rp_*(1-(1/rp_)/(c_/h+1/rp_+1/rd_))}};
    const double a=1/(rp_*c_),k=a+1/(rd_*c_);return {{(h*.5-a*h*h*phi(k*h)[2])/rp_}};
}
std::string Windkessel::checkpoint()const{return pack("RCR",{rp_,c_,rd_,distal_,initial_},{pressure_,reservoir_volume_});}
void Windkessel::restore_checkpoint(const std::string& s){auto v=unpack(s,"RCR",{rp_,c_,rd_,distal_,initial_},2);pressure_=v[0];reservoir_volume_=v[1];}
LinearTube::LinearTube(double length,double area,double rho,double c,std::size_t cells,
                       double p,double q,double cfl)
    :dx_(cells?length/static_cast<double>(cells):0),speed_(c),z_(rho*c/area),
     compliance_per_length_(area/(rho*c*c)),initial_(p),cfl_(cfl) {
    if(!pos(length)||!pos(area)||!pos(rho)||!pos(c)||cells<2||!pos(dx_)||!pos(z_)||
       !pos(compliance_per_length_)||!std::isfinite(p)||!std::isfinite(q)||!pos(cfl_)||cfl_>1)
        throw std::invalid_argument("Invalid linear tube parameters");
    const double wp=p+z_*q,wm=p-z_*q;
    if(!std::isfinite(wp)||!std::isfinite(wm)) throw std::invalid_argument("Invalid initial characteristics");
    plus_.assign(cells,wp);minus_.assign(cells,wm);
}
Vector LinearTube::advance(double t,double h,const Vector& p) {
    return advance_waveform(t,h,{p,p,Waveform::held});
}
Vector LinearTube::advance_waveform(double t,double h,const PressureWaveform& w){
    wave_input(t,h,w,2);
    const double count=std::ceil(h/(cfl_*dx_/speed_));
    if(!pos(count)||count>1000000) throw TrialFailure("Linear tube substep limit");
    const auto n=static_cast<std::size_t>(count);
    const double dt=h/static_cast<double>(n), lambda=(speed_*dt)/dx_;
    if(!pos(dt)||!pos(lambda)||lambda>1+1e-14) throw TrialFailure("Linear tube CFL violation");
    Vector volume(2,0), wp(plus_.size()), wm(minus_.size());
    for(std::size_t k=0;k<n;++k) {
        Vector p=w.end_pa;
        if(w.kind==Waveform::linear){const double a=(static_cast<double>(k)+.5)/static_cast<double>(n);for(std::size_t j=0;j<2;++j)p[j]=(1-a)*w.start_pa[j]+a*w.end_pa[j];}
        const double left=2*p[0]-minus_.front(), right=2*p[1]-plus_.back();
        volume[0]+=dt*((p[0]-minus_.front())/z_);
        volume[1]+=dt*((p[1]-plus_.back())/z_);
        check(volume[0]);check(volume[1]);
        for(std::size_t i=0;i<plus_.size();++i) {
            wp[i]=plus_[i]+lambda*((i?plus_[i-1]:left)-plus_[i]);
            wm[i]=minus_[i]+lambda*((i+1<minus_.size()?minus_[i+1]:right)-minus_[i]);
            check(wp[i]);check(wm[i]);
        }
        plus_.swap(wp);minus_.swap(wm);
    }
    return volume;
}
Vector LinearTube::cell_pressure_pa() const {
    Vector p(plus_.size());for(std::size_t i=0;i<p.size();++i) p[i]=0.5*plus_[i]+0.5*minus_[i];return p;
}
Vector LinearTube::cell_forward_flow_m3_s() const {
    Vector q(plus_.size());for(std::size_t i=0;i<q.size();++i) q[i]=(0.5*plus_[i]-0.5*minus_[i])/z_;return q;
}
double LinearTube::storage_change_m3() const {
    double sum=0;for(double p:cell_pressure_pa()) sum+=p-initial_;
    return compliance_per_length_*dx_*sum;
}
std::string LinearTube::checkpoint()const{
    Vector state=plus_;state.insert(state.end(),minus_.begin(),minus_.end());
    return pack("Tube",{dx_,speed_,z_,compliance_per_length_,initial_,cfl_,static_cast<double>(plus_.size())},state);
}
void LinearTube::restore_checkpoint(const std::string& s){
    auto v=unpack(s,"Tube",{dx_,speed_,z_,compliance_per_length_,initial_,cfl_,static_cast<double>(plus_.size())},2*plus_.size());
    std::copy_n(v.begin(),plus_.size(),plus_.begin());std::copy_n(v.begin()+plus_.size(),minus_.size(),minus_.begin());
}
Chamber::Chamber(double rin,double rout,double emin,double emax,double period,double initial,double v0,double external,bool valves)
 :rin_(rin),rout_(rout),emin_(emin),emax_(emax),period_(period),initial_(initial),v0_(v0),external_(external),volume_(initial),valves_(valves){
    if(!pos(rin)||!pos(rout)||!pos(emin)||!pos(emax)||emax<emin||!pos(period)||!pos(initial)||!std::isfinite(v0)||v0<0||!std::isfinite(external))throw std::invalid_argument("Invalid chamber parameters");
}
double Chamber::elastance(double t)const{return emin_+(emax_-emin_)*.5*(1-std::cos(2*std::acos(-1.)*std::fmod(t,period_)/period_));}
double Chamber::pressure_pa(double t)const{return external_+elastance(t)*(volume_-v0_);}
Vector Chamber::advance(double t,double h,const Vector& p){
    input(t,h,p,2);const double e=elastance(t+h),base=external_+e*(volume_-v0_);
    auto flows=[&](double x){double a=(p[0]-x)/rin_,b=(p[1]-x)/rout_;if(valves_){a=std::max(0.,a);b=std::min(0.,b);}return Vector{a,b};};
    double lo=std::min({base,p[0],p[1]}),hi=std::max({base,p[0],p[1]});
    for(int i=0;i<80;++i){double mid=.5*lo+.5*hi;auto q=flows(mid);double f=(mid-base)/e-h*(q[0]+q[1]);if(f>0)hi=mid;else lo=mid;}
    auto v=flows(.5*lo+.5*hi);for(double& x:v){x*=h;check(x);}const double next=volume_+v[0]+v[1];
    if(!pos(next))throw TrialFailure("Nonpositive chamber volume");
    volume_=next;return v;
}
std::string Chamber::checkpoint()const{return pack("Chamber",{rin_,rout_,emin_,emax_,period_,initial_,v0_,external_,static_cast<double>(valves_)},{volume_});}
void Chamber::restore_checkpoint(const std::string& s){auto v=unpack(s,"Chamber",{rin_,rout_,emin_,emax_,period_,initial_,v0_,external_,static_cast<double>(valves_)},1);if(!pos(v[0]))throw std::invalid_argument("Invalid chamber checkpoint volume");volume_=v[0];}
} // namespace eon::cardio::coupling
