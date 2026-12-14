#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include "be_branch.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <mutex>

namespace eon::cardio::coupling {
namespace {
// Exact, versioned identity of the initial configuration, not the mutable port values.
std::string config_identity(const eon::cardio::Config& c,const std::vector<std::size_t>& ports,double max_h) {
    std::ostringstream s;s.imbue(std::locale::classic());s<<std::setprecision(std::numeric_limits<double>::max_digits10);
    auto str=[&](const std::string& v){s<<std::quoted(v)<<' ';};
    auto nums=[&](std::initializer_list<double> v){for(double x:v)s<<x<<' ';};
    str("EONCardio0D:01d285332ca03dda19558f3aeb7b230e3ce13f57:1");str(c.title);
    nums({c.hr,c.tol,max_h});s<<c.steps_per_cycle<<' '<<c.max_cycles<<' '<<c.min_cycles<<' '<<c.stable_cycles<<' '
       <<c.rk4<<' '<<c.relative_l2<<' '<<c.bounded_leaflet<<' ';
    s<<ports.size()<<' ';for(auto i:ports)s<<i<<' ';
    s<<c.nodes.size()<<' ';for(const auto& n:c.nodes){str(n.name);s<<static_cast<int>(n.activation)<<' ';
        nums({n.ep,n.ea,n.vinit,n.v0,n.pext,n.s,n.slope,n.start,n.rise,n.fall,n.tau1,n.tau2,n.m1,n.m2,n.ks,n.kappa,n.mu_av,n.beta,n.pactive,n.qsource});}
    s<<c.branches.size()<<' ';for(const auto& b:c.branches){str(b.name);str(b.from);str(b.to);s<<b.valve<<' ';
        nums({b.r,b.l,b.k,b.qinit,b.cq,b.kp,b.kf,b.kb,b.kv,b.stop,b.reference,b.min_angle});
        s<<bool(b.dynamic_valve)<<' ';if(b.dynamic_valve){const auto& v=*b.dynamic_valve;nums({v.amax,v.amin,v.length,v.kvo,v.kvc,v.rho,v.zeta0});}
        s<<bool(b.bed)<<' ';if(b.bed){const auto& v=*b.bed;nums({v.r0,v.ptm0,v.pzf,v.pext});}}
    s<<c.diaphragms.size()<<' ';for(const auto& d:c.diaphragms){str(d.name);str(d.atrium);str(d.ventricle);nums({d.mass,d.area,d.ke,d.kf,d.ksta,d.kstv});}
    s<<c.hearts.size()<<' ';for(const auto& h:c.hearts){str(h.name);str(h.la);str(h.lv);str(h.ra);str(h.rv);nums({h.kpc,h.vpc0,h.phi,h.vextra});}
    s<<c.coronary.size()<<' ';for(const auto& l:c.coronary){str(l.name);str(l.from);str(l.to);str(l.heart);str(l.wall);nums({l.depth,l.alpha,l.c1,l.c2,l.v1,l.v2,l.ptm1,l.ptm2,l.r1,l.rm,l.r2});}
    return s.str();
}
// Shared primal/tangent grid, including long-clock rounding. No difference
// in substep scheduling may be introduced by the analytic derivative path.
struct SubstepGrid {
    double start,end,slack,max_h;
    std::size_t count;
    double endpoint(std::size_t k)const{
        return k==count?end:start+(end-start)*(static_cast<double>(k)/static_cast<double>(count));
    }
    double dt(std::size_t k)const{
        const double h=endpoint(k)-endpoint(k-1);
        if(!(h>0)||h>max_h+slack)throw TrialFailure("Unrepresentable 0D substep or step above limit");
        return h;
    }
};
SubstepGrid grid(double t,double h,double max_h){
    const double end=t+h;
    if(!std::isfinite(t)||!std::isfinite(h)||h<=0||!std::isfinite(end)||end<=t)
        throw std::invalid_argument("Invalid 0D adapter interval");
    const double span=end-t;
    const double slack=8*std::numeric_limits<double>::epsilon()*std::max({std::abs(t),std::abs(end),max_h});
    if(slack>1e-6*max_h)throw TrialFailure("0D clock resolution inadequate for substep");
    const double count=std::max(1.,std::ceil((span-slack)/max_h));
    if(!std::isfinite(count)||count<1||count>1000000)throw TrialFailure("0D substep limit");
    return {t,end,slack,max_h,static_cast<std::size_t>(count)};
}
using Link=std::pair<std::size_t,std::size_t>;
std::vector<Link> links(const eon::cardio::Config& c){
    std::map<std::string,std::size_t> index;
    for(std::size_t i=0;i<c.nodes.size();++i)index.emplace(c.nodes[i].name,i);
    std::vector<Link> result;result.reserve(c.branches.size());
    for(const auto& b:c.branches)result.emplace_back(index.at(b.from),index.at(b.to));
    return result;
}
struct BeTangent {
    linearization::DomainBlock block;
    Matrix out_x,out_p;
    Vector g,inertial;
};
// Derivatives with respect to current nodal pressures (mmHg) and macro-end
// coupling pressure (Pa). Old volume and branch-flow sensitivities propagate.
BeTangent be_tangent(const eon::cardio::Config& cfg,const std::vector<std::size_t>& ports,
    const std::vector<Link>& edges,double dt,double weight,const Matrix& old_v,const Matrix& old_q){
    using eon::cardio::Activation;
    const auto n=cfg.nodes.size(),m=ports.size();
    BeTangent z;
    z.out_x.assign(n,Vector(n));z.out_p.assign(n,Vector(m));
    z.g.resize(edges.size());z.inertial.resize(edges.size());
    for(std::size_t k=0;k<edges.size();++k){
        const auto [a,b]=edges[k];const auto& e=cfg.branches[k];
        const double inertia=e.l/dt,denom=e.r+inertia;
        if(!std::isfinite(inertia)||!std::isfinite(denom)||!(denom>0))
            throw TrialFailure("Invalid linear BE branch tangent");
        const double g=1./denom,ig=inertia/denom;z.g[k]=g;z.inertial[k]=ig;
        z.out_x[a][a]+=g;z.out_x[b][b]+=g;z.out_x[a][b]-=g;z.out_x[b][a]-=g;
        for(std::size_t j=0;j<m;++j){
            const double q=ig*old_q[k][j];z.out_p[a][j]+=q;z.out_p[b][j]-=q;
        }
    }
    auto& b=z.block;b.residual.assign(n,0.);b.volume.assign(m,0.);
    b.A=z.out_x;b.B=z.out_p;b.C.assign(m,Vector(n));b.D.assign(m,Vector(m));
    for(std::size_t i=0;i<n;++i){
        const auto& node=cfg.nodes[i];
        if(node.activation==Activation::pressure){
            std::fill(b.A[i].begin(),b.A[i].end(),0.);b.A[i][i]=1.;
            std::fill(b.B[i].begin(),b.B[i].end(),0.);
            const auto it=std::find(ports.begin(),ports.end(),i);
            if(it!=ports.end())b.B[i][static_cast<std::size_t>(it-ports.begin())]=-weight/pa_per_mmhg;
        }else if(node.activation!=Activation::junction){
            const double d=dt*node.ep+node.s;
            if(!std::isfinite(d)||!(d>0))throw TrialFailure("Invalid linear BE storage tangent");
            b.A[i][i]+=1./d;
            for(std::size_t j=0;j<m;++j)b.B[i][j]-=node.ep/d*old_v[i][j];
        }
    }
    for(std::size_t i=0;i<m;++i){
        for(std::size_t j=0;j<n;++j)b.C[i][j]=dt*m3_per_ml*z.out_x[ports[i]][j];
        for(std::size_t j=0;j<m;++j)b.D[i][j]=dt*m3_per_ml*z.out_p[ports[i]][j];
    }
    return z;
}
// All substep node pressures, storage volumes and branch flows are
// independent unknowns. This is the native BE algebra before local
// constitutive elimination, not the residual of a converged local solve.
std::size_t be_window_width(const eon::cardio::Config& c,const SubstepGrid& g){
    const auto n=c.nodes.size(),m=c.branches.size();
    constexpr std::size_t bound=200000;
    if(!n||n>bound/2||m>bound-2*n||!g.count||g.count>256||(2*n+m)>bound/g.count)
        throw std::invalid_argument("Expanded BE field-window bound exceeded");
    return 2*n+m;
}
// Match the time-only elastance convention in the pinned native BE
// Network::elastance (01d28533, Liang atrium/ventricle and cosine pulses).
// Evaluate at each physical right endpoint, not at the macro-window start.
// Other activation laws stay fail-closed in supports_full_field_be().
double be_elastance(const eon::cardio::Node& u,double hr,double t){
    using eon::cardio::Activation;
    if(u.activation==Activation::passive||u.activation==Activation::pressure||
       u.activation==Activation::junction)return u.ep;
    constexpr double pi=3.14159265358979323846;
    const double T=60/hr,x=std::fmod(t,T);
    double a=0.;
    if(u.activation==Activation::cosine){
        const double age=x<u.start?x+(T-u.start):x-u.start;
        if(age<u.rise)a=.5*(1-std::cos(pi*age/u.rise));
        else if(age<u.rise+u.fall)a=.5*(1+std::cos(pi*(age-u.rise)/u.fall));
    }else if(u.activation==Activation::atrium||u.activation==Activation::ventricle){
        const double tv=.714*(-.33*T*T+.69*T+.029),ta=.6*tv;
        const double tau=(30.2*std::exp(-hr/81.2)+31.4)*.001;
        if(!(tv>0&&tv<T&&2*ta<T&&ta+.05<T))
            throw TrialFailure("Invalid expanded BE active elastance timing");
        if(u.activation==Activation::atrium){
            double age=x-(T-ta-.05);if(age<0)age+=T;
            if(age<2*ta)a=.5*(1-std::cos(pi*age/ta));
        }else if(x<=tv){
            const double angle=pi*x/tv;
            a=.5*(1-std::cos(angle))+std::exp(-(T-tv)/tau)*std::cos(angle/2);
        }else a=std::exp(-(x-tv)/tau);
    }else throw std::invalid_argument("Unsupported expanded BE activation law");
    const double E=u.ep+u.ea*a;
    if(!std::isfinite(E)||!(E>0.))throw TrialFailure("Invalid expanded BE active elastance");
    return E;
}
struct BeFieldWindow{
    using Activation=eon::cardio::Activation;
    using Crossings=std::vector<std::vector<std::pair<std::size_t,double>>>;
    eon::cardio::Config cfg;
    eon::cardio::State old;
    std::vector<std::size_t> ports,port_index;
    Crossings crossings;
    std::vector<std::pair<std::size_t,double>> other;
    double supplied;
    SubstepGrid steps;
    PressureWaveform wave;
    std::vector<Link> edges;
    std::size_t n,m,width,total;
    // Selected generalized derivative, frozen at this Newton candidate.
    std::vector<unsigned char> conducting;
    std::vector<detail::BeBranch> branch_laws;
    Vector branch_diagonal;
    Vector elastance; // time-only coefficients [substep][node]
    mutable std::once_flag factors_once;
    mutable std::vector<linearization::DenseFactor> factors;
    BeFieldWindow(const eon::cardio::Config& c,const eon::cardio::State& o,
        const std::vector<std::size_t>& p,const Crossings& cr,
        const std::vector<std::pair<std::size_t,double>>& ex,double q,
        SubstepGrid g,const PressureWaveform& w,const Vector& point):
        cfg(c),old(o),ports(p),port_index(c.nodes.size(),p.size()),crossings(cr),other(ex),
        supplied(q),steps(g),wave(w),edges(links(c)),n(c.nodes.size()),m(edges.size()),
        width(be_window_width(c,g)),total(width*g.count){
        if(w.start_pa.size()!=p.size()||w.end_pa.size()!=p.size()||
           (w.kind!=Waveform::held&&w.kind!=Waveform::linear)||
           (w.kind==Waveform::held&&w.start_pa!=w.end_pa))
            throw std::invalid_argument("Expanded BE waveform shape");
        linearization::finite_vector(w.start_pa,"Nonfinite BE start pressure");
        linearization::finite_vector(w.end_pa,"Nonfinite BE endpoint pressure");
        for(std::size_t j=0;j<ports.size();++j)port_index[ports[j]]=j;
        check(point,total);
        elastance.reserve(steps.count*n);
        for(std::size_t k=0;k<steps.count;++k)
            for(const auto& z:cfg.nodes)
                elastance.push_back(be_elastance(z,cfg.hr,steps.endpoint(k+1)));
        conducting.reserve(steps.count*m);
        branch_laws.reserve(steps.count*m);
        branch_diagonal.reserve(steps.count*m);
        for(std::size_t k=0;k<steps.count;++k)for(std::size_t j=0;j<m;++j){
            const auto [a,b]=edges[j];
            const auto& e=cfg.branches[j];
            const double inertia=e.l/steps.dt(k+1);
            const detail::BeBranch law{inertia,e.r+inertia,e.k,e.valve};
            const double dp=point[k*width+a]-point[k*width+b];
            const double prev=k?point[(k-1)*width+2*n+j]:old.q[j];
            const double slope=law.slope(point[k*width+2*n+j]);
            if(!std::isfinite(law.drive(dp,prev))||!std::isfinite(slope)||!(slope>0.))
                throw TrialFailure("Invalid expanded BE branch derivative");
            branch_laws.push_back(law);
            conducting.push_back(law.conducting(dp,prev));
            branch_diagonal.push_back(slope);
        }
    }
    double weight(std::size_t k)const{
        return wave.kind==Waveform::held?1.:static_cast<double>(k+1)/static_cast<double>(steps.count);
    }
    double prescribed(std::size_t i,std::size_t k)const{
        const auto j=port_index[i];
        if(j==ports.size())return cfg.nodes[i].pext;
        if(wave.kind==Waveform::held||wave.start_pa==wave.end_pa)return wave.end_pa[j]/pa_per_mmhg;
        const double a=weight(k);
        return ((1.-a)*wave.start_pa[j]+a*wave.end_pa[j])/pa_per_mmhg;
    }
    Vector outflow(const double* q)const{
        Vector out(n);
        for(std::size_t j=0;j<m;++j){const auto [a,b]=edges[j];out[a]+=q[j];out[b]-=q[j];}
        return out;
    }
    // Primal and frozen generalized action share the native BE momentum law.
    // The open/closed choice includes the actual previous substep flow.
    Vector stage(const double* x,const double* pv,const double* pq,std::size_t k,bool linear)const{
        const double dt=steps.dt(k+1);
        const auto* v=x+n;const auto* q=x+2*n;
        const auto out=outflow(q);Vector r(width);
        for(std::size_t i=0;i<n;++i){
            const auto& z=cfg.nodes[i];
            if(z.activation==Activation::pressure)r[i]=x[i]-(linear?0.:prescribed(i,k));
            else if(z.activation==Activation::junction)r[i]=out[i]-(linear?0.:z.qsource);
            else r[i]=x[i]-elastance[k*n+i]*(v[i]-(linear?0.:z.v0))-z.s*(v[i]-pv[i])/dt-(linear?0.:z.pext);
            r[n+i]=v[i]-pv[i]+(z.ep>0.?dt*out[i]:0.);
        }
        for(std::size_t j=0;j<m;++j){
            const auto [a,b]=edges[j];const auto idx=k*m+j;
            const auto& law=branch_laws[idx];
            const double dp=x[a]-x[b];
            r[2*n+j]=linear?law.action(dp,pq[j],q[j],branch_diagonal[idx],conducting[idx]):
                law.residual(dp,pq[j],q[j]);
        }
        return r;
    }
    void check(const Vector& x,std::size_t expected)const{
        if(x.size()!=expected)throw std::invalid_argument("Expanded BE field shape");
        linearization::finite_vector(x,"Nonfinite expanded BE field");
    }
    Vector evaluate(const Vector& x,bool linear)const{
        check(x,total);Vector r; r.reserve(total);
        Vector zero_v(n),zero_q(m);
        for(std::size_t k=0;k<steps.count;++k){
            const auto* cur=x.data()+k*width;
            const auto* pv=k?cur-width+n:(linear?zero_v.data():old.v.data());
            const auto* pq=k?cur-width+2*n:(linear?zero_q.data():old.q.data());
            auto a=stage(cur,pv,pq,k,linear);r.insert(r.end(),a.begin(),a.end());
        }
        linearization::finite_vector(r,"Nonfinite expanded BE residual");return r;
    }
    Vector pressure_action(const Vector& p)const{
        check(p,ports.size());Vector r(total);
        for(std::size_t k=0;k<steps.count;++k)
            for(std::size_t j=0;j<ports.size();++j)r[k*width+ports[j]]=-weight(k)*p[j]/pa_per_mmhg;
        return r;
    }
    static double sum(const std::vector<std::pair<std::size_t,double>>& c,const double* q){
        double v=0.;for(const auto& e:c)v+=e.second*q[e.first];return v;
    }
    Vector exchange(const Vector& x)const{
        check(x,total);Vector v(ports.size());
        for(std::size_t k=0;k<steps.count;++k){
            const auto* q=x.data()+k*width+2*n;const double dt=steps.dt(k+1);
            for(std::size_t i=0;i<v.size();++i)v[i]+=dt*m3_per_ml*sum(crossings[i],q);
        }
        linearization::finite_vector(v,"Nonfinite expanded BE exchange");return v;
    }
    // Optional PC: chronological solve of the block-lower-triangular
    // internal time system, factoring ONLY each local substep block.
    // The exact full-field action does not build these factors.
    Vector inverse(const Vector& rhs)const{
        check(rhs,total);
        if(width>512)throw std::invalid_argument("Expanded BE substep PC dense bound");
        std::call_once(factors_once,[&]{
            std::vector<linearization::DenseFactor> next;next.reserve(steps.count);
            Vector zv(n),zq(m);
            for(std::size_t k=0;k<steps.count;++k){
                Matrix a(width,Vector(width));
                for(std::size_t j=0;j<width;++j){
                    Vector e(width);e[j]=1.;const auto y=stage(e.data(),zv.data(),zq.data(),k,true);
                    for(std::size_t i=0;i<width;++i)a[i][j]=y[i];
                }
                next.emplace_back(std::move(a));
            }
            factors.swap(next);
        });
        Vector x; x.reserve(total);
        for(std::size_t k=0;k<steps.count;++k){
            Vector b(rhs.begin()+k*width,rhs.begin()+(k+1)*width);
            if(k){
                const double dt=steps.dt(k+1);const auto* prev=x.data()+(k-1)*width;
                for(std::size_t i=0;i<n;++i){
                    const auto& z=cfg.nodes[i];
                    if(z.activation!=Activation::pressure&&z.activation!=Activation::junction)
                        b[i]-=z.s/dt*prev[n+i];
                    b[n+i]+=prev[n+i];
                }
                for(std::size_t j=0;j<m;++j)
                    if(conducting[k*m+j])b[2*n+j]+=branch_laws[k*m+j].inertia*prev[2*n+j];
            }
            const auto y=factors[k].solve(std::move(b));x.insert(x.end(),y.begin(),y.end());
        }
        return x;
    }
    // Independent native eliminated-equation audit, including every
    // intermediate accepted state, before retaining the final fields.
    eon::cardio::State accepted(Vector& x)const{
        const auto r=evaluate(x,false);
        for(double f:r)if(std::abs(f)>=1e-8)throw TrialFailure("Expanded BE residual above tolerance");
        auto next=old;
        for(std::size_t k=0;k<steps.count;++k){
            auto* cur=x.data()+k*width;const auto* v=cur+n;auto* q=cur+2*n;
            const double dt=steps.dt(k+1);Vector native_q(m);
            for(std::size_t j=0;j<m;++j){
                const auto [a,b]=edges[j];const auto& law=branch_laws[k*m+j];
                try{native_q[j]=law.eliminated(cur[a]-cur[b],next.q[j]);}
                catch(const std::runtime_error& e){throw TrialFailure(e.what());}
                if(law.diode&&native_q[j]>0.&&q[j]<0.)
                    throw TrialFailure("Expanded BE negative conducting diode flow");
                if(!std::isfinite(native_q[j])||std::abs(q[j]-native_q[j])>1e-8+1e-10*std::abs(native_q[j]))
                    throw TrialFailure("Expanded BE branch momentum parity failed");
                // Use exact zero for a closed valve in accepted history AND
                // the exchange ledger. A later inertial substep sees this zero.
                if(law.diode&&native_q[j]==0.)q[j]=0.;
            }
            const auto out=outflow(native_q.data());
            for(std::size_t i=0;i<n;++i){
                const auto& z=cfg.nodes[i];double f=0.;
                if(z.activation==Activation::pressure)f=cur[i]-prescribed(i,k);
                else if(z.activation==Activation::junction)f=out[i]-z.qsource;
                else {
                    const double E=elastance[k*n+i];
                    f=out[i]+(cur[i]-(z.pext+E*(next.v[i]-z.v0)))/(dt*E+z.s);
                }
                const double expected=next.v[i]-(z.ep>0.?dt*out[i]:0.);
                if(!std::isfinite(f)||std::abs(f)>=1e-8||v[i]<-1e-9||
                   std::abs(v[i]-expected)>1e-8+1e-10*std::abs(expected)||
                   (z.ep==0.&&v[i]!=0.))
                    throw TrialFailure("Expanded BE native storage or nodal residual parity failed");
            }
            next.p.assign(cur,cur+n);next.v.assign(v,v+n);next.q.assign(q,q+m);
        }
        // Canonicalization cannot bypass the residual acceptance gate.
        for(double f:evaluate(x,false))if(std::abs(f)>=1e-8)
            throw TrialFailure("Canonical expanded BE residual above tolerance");
        return next;
    }
    double external_increment(const Vector& x)const{
        double v=0.;
        for(std::size_t k=0;k<steps.count;++k)
            v+=steps.dt(k+1)*m3_per_ml*(supplied+sum(other,x.data()+k*width+2*n));
        if(!std::isfinite(v))throw TrialFailure("Nonfinite expanded BE external supply");
        return v;
    }
};
constexpr auto state_members={&eon::cardio::State::p,&eon::cardio::State::v,&eon::cardio::State::q,
    &eon::cardio::State::motion,&eon::cardio::State::ppc,&eon::cardio::State::qforward,&eon::cardio::State::qmean};
}

Cardio0DAdapter::Cardio0DAdapter(eon::cardio::Config cfg,
        std::vector<std::string> names,double max_h)
    : cfg_(std::move(cfg)),max_h_(max_h),initial_volume_(0) {
    if(names.empty() || !std::isfinite(max_h_) || max_h_<=0)
        throw std::invalid_argument("Invalid 0D adapter ports/substep");
    const eon::cardio::Network net(cfg_); // upstream topology validation
    std::map<std::string,std::size_t> index;
    for(std::size_t i=0;i<cfg_.nodes.size();++i) {
        index.emplace(cfg_.nodes[i].name,i); supplied_+=cfg_.nodes[i].qsource;
    }
    std::set<std::size_t> unique;
    for(const auto& name:names) {
        auto it=index.find(name);
        if(it==index.end() || cfg_.nodes[it->second].activation!=eon::cardio::Activation::pressure ||
           !unique.insert(it->second).second)
            throw std::invalid_argument("0D port must be a unique prescribed pressure node: "+name);
        ports_.push_back(it->second); crossings_.emplace_back();
    }
    for(std::size_t j=0;j<cfg_.branches.size();++j) {
        const auto& b=cfg_.branches[j];
        auto add=[&](const std::string& name,double sign) {
            const auto i=index.at(name);
            if(cfg_.nodes[i].activation!=eon::cardio::Activation::pressure) return;
            auto it=std::find(ports_.begin(),ports_.end(),i);
            if(it==ports_.end()) other_crossings_.emplace_back(j,sign);
            else crossings_[static_cast<std::size_t>(it-ports_.begin())].emplace_back(j,sign);
        };
        add(b.from,1);add(b.to,-1);
    }
    for(const auto& c:crossings_) if(c.empty()) throw std::invalid_argument("Isolated 0D port");
    identity_=config_identity(cfg_,ports_,max_h_);
    state_=net.initial();
    initial_volume_=std::accumulate(state_.v.begin(),state_.v.end(),0.0);
    if(!std::isfinite(initial_volume_)||!std::isfinite(supplied_))
        throw std::invalid_argument("Nonfinite initial 0D inventory or supply");
}
Vector Cardio0DAdapter::advance(double t,double h,const Vector& p) {return advance_waveform(t,h,{p,p,Waveform::held});}
Vector Cardio0DAdapter::advance_waveform(double t,double h,const PressureWaveform& wave) {
    const auto& p=wave.end_pa;
    const bool linear=wave.kind==Waveform::linear&&wave.start_pa!=p;
    if(wave.start_pa.size()!=p.size())throw std::invalid_argument("0D waveform size mismatch");
    for(double v:wave.start_pa)if(!std::isfinite(v))throw TrialFailure("Nonfinite 0D start pressure");
#ifndef EON_CARDIO0D_STAGE_WAVEFORM
    if(linear&&cfg_.rk4)throw std::invalid_argument("Variable-pressure RK4 requires upstream stage-aware boundary evaluation");
#endif
    const double end=t+h;
    if(!std::isfinite(t)||t!=time_||!std::isfinite(h)||h<=0||!std::isfinite(end)||end<=t||p.size()!=ports_.size())
        throw std::invalid_argument("Invalid 0D adapter interval or port count; start time must match state");
    const auto steps=grid(t,h,max_h_);const auto n=steps.count;
    // Local copies also protect the adapter when advanced outside Coupler.
    auto cfg=cfg_;auto next_state=state_;double external=external_;
    for(std::size_t i=0;i<p.size();++i) {
        if(!std::isfinite(p[i])) throw TrialFailure("Nonfinite 0D interface pressure");
        cfg.nodes[ports_[i]].pext=p[i]/pa_per_mmhg;
    }
    Vector vol(p.size(),0);
    try {
        std::optional<eon::cardio::Network> net;
        if(!linear||cfg.rk4)net.emplace(cfg);
#ifdef EON_CARDIO0D_STAGE_WAVEFORM
        Vector stage_start(cfg.nodes.size()),stage_end(cfg.nodes.size());
        for(std::size_t i=0;i<cfg.nodes.size();++i)
            stage_start[i]=stage_end[i]=cfg.nodes[i].pext;
#endif
        for(std::size_t k=0;k<n;++k) {
            const double time=steps.endpoint(k+1),dt=steps.dt(k+1);
            if(linear&&!cfg.rk4){
                const double a=static_cast<double>(k+1)/static_cast<double>(n);
                for(std::size_t i=0;i<p.size();++i)cfg.nodes[ports_[i]].pext=((1-a)*wave.start_pa[i]+a*p[i])/pa_per_mmhg;
                net.emplace(cfg);
            }
            // Native BE initializes its Newton iterate from old.p and may
            // terminate on an absolute mixed pressure/flow residual before
            // applying a tiny prescribed-pressure increment. A pressure
            // node has no storage or inertial pressure history: only old.v
            // and old.q enter the BE time residual. Seed the algebraic
            // pressure DOFs with the exact substep command, not the previous
            // accepted pressure. Keep the RK4 stage history unchanged.
            if(!cfg.rk4)
                for(const auto i:ports_)next_state.p.at(i)=cfg.nodes[i].pext;
            eon::cardio::State next;
#ifdef EON_CARDIO0D_STAGE_WAVEFORM
            if(linear&&cfg.rk4){
                const double a=static_cast<double>(k)/static_cast<double>(n);
                const double b=static_cast<double>(k+1)/static_cast<double>(n);
                for(std::size_t i=0;i<p.size();++i){
                    stage_start[ports_[i]]=((1-a)*wave.start_pa[i]+a*p[i])/pa_per_mmhg;
                    stage_end[ports_[i]]=((1-b)*wave.start_pa[i]+b*p[i])/pa_per_mmhg;
                }
                next=net->step_pressure_linear(time,dt,next_state,stage_start,stage_end);
            }else
#endif
                next=net->step(time,dt,next_state);
            // RK4 uses stage-weighted flow; backward Euler uses end-step flow.
            const auto& q=cfg.rk4?next.qmean:next.q;
            if(q.size()!=cfg.branches.size()) throw std::logic_error("Upstream 0D flux quadrature contract changed");
            auto sum=[&](const auto& c) {
                double v=0;for(auto entry:c) v+=entry.second*q.at(entry.first);return v;
            };
            for(std::size_t i=0;i<vol.size();++i) {
                vol[i]+=dt*m3_per_ml*sum(crossings_[i]);
                if(!std::isfinite(vol[i])) throw TrialFailure("Nonfinite 0D port volume");
            }
            external+=dt*m3_per_ml*(supplied_+sum(other_crossings_));
            if(!std::isfinite(external)) throw TrialFailure("Nonfinite 0D external volume");
            next_state=std::move(next);
        }
    } catch(const TrialFailure&) {throw;}
      catch(const std::runtime_error& e) {throw TrialFailure(std::string("0D integration failed: ")+e.what());}
    state_=std::move(next_state);cfg_=std::move(cfg);external_=external;time_=end;last_substeps_=steps.count;
    return vol;
}
bool Cardio0DAdapter::supports_full_field_be() const noexcept {
    using eon::cardio::Activation;
    if(cfg_.rk4||!cfg_.hearts.empty()||!cfg_.diaphragms.empty()||!cfg_.coronary.empty())return false;
    for(const auto& n:cfg_.nodes){
        if(n.activation!=Activation::passive&&n.activation!=Activation::junction&&n.activation!=Activation::pressure&&
           n.activation!=Activation::atrium&&n.activation!=Activation::ventricle&&n.activation!=Activation::cosine)return false;
        if(n.slope!=0.||n.beta!=0.||n.pactive!=0.)return false;
        if((n.activation==Activation::passive||n.activation==Activation::junction||n.activation==Activation::pressure)&&n.ea!=0.)return false;
    }
    for(const auto& b:cfg_.branches)
        if(b.k<0.||b.cq!=0.||b.kp!=0.||b.dynamic_valve||b.bed||
           !(b.r>0.||b.l>0.))return false;
    return true;
}
bool Cardio0DAdapter::supports_linear_be() const noexcept {
    using eon::cardio::Activation;
    return supports_full_field_be()&&std::all_of(cfg_.nodes.begin(),cfg_.nodes.end(),[](const auto& n){
        return n.activation==Activation::passive||n.activation==Activation::junction||n.activation==Activation::pressure;
    })&&std::none_of(cfg_.branches.begin(),cfg_.branches.end(),[](const auto& b){return b.valve||b.k!=0.;});
}
linearization::DomainBlock Cardio0DAdapter::linearize_be(double t,double h,const Vector& x,const Vector& p) const {
    using eon::cardio::Activation;
    if(!supports_linear_be())throw std::invalid_argument("Native BE residual requires smooth linear passive physics");
    if(t!=time_||x.size()!=cfg_.nodes.size()||p.size()!=ports_.size())
        throw std::invalid_argument("Native BE linearization state or clock mismatch");
    linearization::finite_vector(x,"Nonfinite trial node pressure");
    linearization::finite_vector(p,"Nonfinite trial coupling pressure");
    const auto steps=grid(t,h,max_h_);if(steps.count!=1)
        throw std::invalid_argument("Native BE residual describes one substep, not a macro-window");
    const double dt=steps.dt(1);const auto edges=links(cfg_);const auto m=ports_.size(),n=x.size();
    auto z=be_tangent(cfg_,ports_,edges,dt,1.,Matrix(n,Vector(m)),Matrix(edges.size(),Vector(m)));
    Vector out(n);
    for(std::size_t k=0;k<edges.size();++k){
        const auto [a,b]=edges[k];const auto& e=cfg_.branches[k];
        // Match the actual upstream eliminated branch equation and units.
        const double q=(x[a]-x[b]+(e.l/dt)*state_.q[k])/(e.r+e.l/dt);
        out[a]+=q;out[b]-=q;
    }
    auto& b=z.block;
    for(std::size_t i=0;i<n;++i){
        const auto& node=cfg_.nodes[i];
        if(node.activation==Activation::pressure){
            const auto it=std::find(ports_.begin(),ports_.end(),i);
            const double value=it==ports_.end()?node.pext:p[static_cast<std::size_t>(it-ports_.begin())]/pa_per_mmhg;
            b.residual[i]=x[i]-value;
        }else if(node.activation==Activation::junction)b.residual[i]=out[i]-node.qsource;
        else b.residual[i]=out[i]+(x[i]-(node.pext+node.ep*(state_.v[i]-node.v0)))/(dt*node.ep+node.s);
    }
    for(std::size_t i=0;i<m;++i)b.volume[i]=dt*m3_per_ml*out[ports_[i]];
    linearization::validate(b);return std::move(z.block);
}
FullFieldErrorState Cardio0DAdapter::accepted_error_state()const{
    FullFieldErrorState out;
    for(const auto* f:{&state_.p,&state_.v,&state_.q})
        out.values.insert(out.values.end(),f->begin(),f->end());
    // Reference units: 100 mmHg, 100 mL and 100 mL/s respectively.
    out.scale.assign(out.values.size(),100.);
    return out;
}
FullFieldInitial Cardio0DAdapter::field_initial(double t,double h)const{
    if(!supports_full_field_be()||t!=time_)
        throw std::invalid_argument("Full-field native 0D requires supported BE activation and branch physics");
    const auto steps=grid(t,h,max_h_);const auto width=be_window_width(cfg_,steps);
    FullFieldInitial out;out.state.reserve(width*steps.count);
    for(std::size_t k=0;k<steps.count;++k){
        out.state.insert(out.state.end(),state_.p.begin(),state_.p.end());
        out.state.insert(out.state.end(),state_.v.begin(),state_.v.end());
        out.state.insert(out.state.end(),state_.q.begin(),state_.q.end());
    }
    out.variable_scale.assign(out.state.size(),100.);out.residual_scale.assign(out.state.size(),1.);
    return out;
}
linearization::DomainActions Cardio0DAdapter::field_linearization(double t,double h,
    const Vector& x,const PressureWaveform& w)const{
    if(w.start_pa.size()!=ports_.size()||(w.kind!=Waveform::held&&w.kind!=Waveform::linear)||
       (w.kind==Waveform::held&&w.start_pa!=w.end_pa))
        throw std::invalid_argument("Invalid native 0D full-field waveform");
    linearization::finite_vector(w.start_pa,"Nonfinite native 0D start pressure");
    if(!supports_full_field_be()||t!=time_)throw std::invalid_argument("Expanded BE physics or clock");
    const auto steps=grid(t,h,max_h_);
    // Preserve the explicit one-substep nodal-only API for existing callers.
    if(steps.count==1&&x.size()==state_.p.size())
        return linearization::make_dense_actions(linearize_be(t,h,x,w.end_pa));
    const auto b=std::make_shared<BeFieldWindow>(cfg_,state_,ports_,crossings_,other_crossings_,supplied_,steps,w,x);
    linearization::DomainActions a;
    a.residual=b->evaluate(x,false);a.volume=b->exchange(x);
    a.A=[b](const Vector& z){return b->evaluate(z,true);};
    a.B=[b](const Vector& z){return b->pressure_action(z);};
    a.C=[b](const Vector& z){return b->exchange(z);};
    a.D=[b](const Vector& z){b->check(z,b->ports.size());return Vector(b->ports.size());};
    a.solve_A=[b](const Vector& z){return b->inverse(z);};
    return a;
}
Vector Cardio0DAdapter::accept_field(double t,double h,const Vector& x,const PressureWaveform& w){
    if(!supports_full_field_be()||t!=time_)throw std::invalid_argument("Expanded BE acceptance physics or clock");
    const auto window=grid(t,h,max_h_);
    if(window.count!=1||x.size()!=state_.p.size()){
        const BeFieldWindow b(cfg_,state_,ports_,crossings_,other_crossings_,supplied_,window,w,x);
        auto canonical=x;
        auto next=b.accepted(canonical);const auto v=b.exchange(canonical);
        const double external=external_+b.external_increment(canonical);
        if(!std::isfinite(external))throw TrialFailure("Nonfinite expanded BE external supply");
        auto cfg=cfg_;
        for(std::size_t i=0;i<ports_.size();++i)cfg.nodes[ports_[i]].pext=w.end_pa[i]/pa_per_mmhg;
        cfg_=std::move(cfg);state_=std::move(next);external_=external;time_=window.end;last_substeps_=window.count;return v;
    }
    // Native passive BE has algebraically eliminated branch flow and
    // storage update. Reconstruct exactly from the globally solved node
    // pressures, without calling Network::step or another local Newton.
    const auto b=field_linearization(t,h,x,w);
    for(double f:b.residual)if(std::abs(f)>=1e-8)
        throw TrialFailure("Native 0D full-field residual above BE acceptance tolerance");
    const auto steps=grid(t,h,max_h_);const double dt=steps.dt(1);
    auto cfg=cfg_;auto next=state_;
    for(std::size_t i=0;i<ports_.size();++i)cfg.nodes[ports_[i]].pext=w.end_pa[i]/pa_per_mmhg;
    const auto edges=links(cfg);Vector out(x.size());
    next.p=x;
    for(std::size_t k=0;k<edges.size();++k){
        const auto [a,z]=edges[k];const auto& e=cfg.branches[k];
        const double inertia=e.l/dt,q=(x[a]-x[z]+inertia*state_.q[k])/(e.r+inertia);
        if(!std::isfinite(q))throw TrialFailure("Invalid reconstructed native BE flow");
        next.q[k]=q;out[a]+=q;out[z]-=q;
    }
    for(std::size_t i=0;i<x.size();++i){
        if(cfg.nodes[i].ep>0.)next.v[i]=state_.v[i]-dt*out[i];
        if(!std::isfinite(next.v[i])||next.v[i]<-1e-9)
            throw TrialFailure("Invalid reconstructed native BE volume");
    }
    auto sum=[&](const auto& c){double v=0.;for(const auto& entry:c)v+=entry.second*next.q.at(entry.first);return v;};
    Vector v(ports_.size());
    for(std::size_t i=0;i<v.size();++i)v[i]=dt*m3_per_ml*sum(crossings_[i]);
    const double external=external_+dt*m3_per_ml*(supplied_+sum(other_crossings_));
    linearization::finite_vector(v,"Nonfinite native full-field exchange");
    if(!std::isfinite(external))throw TrialFailure("Nonfinite native full-field external supply");
    cfg_=std::move(cfg);state_=std::move(next);external_=external;time_=steps.end;last_substeps_=steps.count;
    return v;
}
Matrix Cardio0DAdapter::volume_jacobian(double t,double h,const PressureWaveform& w) const {
    if(!supports_linear_be())return {};
    if(t!=time_||w.start_pa.size()!=ports_.size()||w.end_pa.size()!=ports_.size()||
       (w.kind!=Waveform::held&&w.kind!=Waveform::linear))
        throw std::invalid_argument("Invalid native BE sensitivity interval or waveform");
    linearization::finite_vector(w.start_pa,"Nonfinite start pressure");
    linearization::finite_vector(w.end_pa,"Nonfinite end pressure");
    const auto steps=grid(t,h,max_h_);const auto n=cfg_.nodes.size(),m=ports_.size();
    const auto edges=links(cfg_);
    Matrix old_v(n,Vector(m)),old_q(edges.size(),Vector(m)),J(m,Vector(m));
    for(std::size_t k=1;k<=steps.count;++k){
        const double dt=steps.dt(k);
        // Even a currently flat linear waveform has ramp sensitivity:
        // the start pressure is held fixed under endpoint perturbations.
        const double weight=w.kind==Waveform::linear?static_cast<double>(k)/steps.count:1.;
        const auto z=be_tangent(cfg_,ports_,edges,dt,weight,old_v,old_q);
        const auto c=linearization::condense(z.block);
        for(std::size_t i=0;i<m;++i)for(std::size_t j=0;j<m;++j)J[i][j]+=c.J[i][j];
        Matrix out(n,Vector(m));
        for(std::size_t i=0;i<edges.size();++i){
            const auto [a,b]=edges[i];
            for(std::size_t j=0;j<m;++j){
                const double q=z.g[i]*(c.state_response[a][j]-c.state_response[b][j])+z.inertial[i]*old_q[i][j];
                old_q[i][j]=q;out[a][j]+=q;out[b][j]-=q;
            }
        }
        for(std::size_t i=0;i<n;++i)if(cfg_.nodes[i].activation==eon::cardio::Activation::passive)
            for(std::size_t j=0;j<m;++j)old_v[i][j]-=dt*out[i][j];
        linearization::shape(old_v,n,m,"Nonfinite volume sensitivity");
        linearization::shape(old_q,edges.size(),m,"Nonfinite branch-flow sensitivity");
    }
    linearization::shape(J,m,m,"Nonfinite native 0D volume Jacobian");
    return J;
}
std::string Cardio0DAdapter::checkpoint() const {
    std::ostringstream s;s.imbue(std::locale::classic());s<<std::setprecision(std::numeric_limits<double>::max_digits10);
    s<<"CARDIO0D 1 "<<std::quoted(identity_)<<' '<<time_<<' '<<external_<<' '<<initial_volume_<<' ';
    for(auto i:ports_)s<<cfg_.nodes[i].pext<<' ';
    for(auto member:state_members){const auto& v=state_.*member;s<<v.size()<<' ';for(double x:v)s<<x<<' ';}
    return s.str();
}
void Cardio0DAdapter::restore_checkpoint(const std::string& data) {
    std::istringstream s(data);s.imbue(std::locale::classic());
    std::string tag,identity;int version=0;double t=0,ext=0,initial=0;
    if(!(s>>tag>>version>>std::quoted(identity)>>t>>ext>>initial)||tag!="CARDIO0D"||version!=1||
       identity!=identity_||!std::isfinite(t)||t<0||!std::isfinite(ext)||initial!=initial_volume_)
        throw std::invalid_argument("Incompatible 0D checkpoint");
    auto cfg=cfg_;auto next=state_;
    for(auto i:ports_)if(!(s>>cfg.nodes[i].pext)||!std::isfinite(cfg.nodes[i].pext))throw std::invalid_argument("Invalid 0D checkpoint pressure");
    for(auto member:state_members){
        auto& v=next.*member;std::size_t n=0;
        if(!(s>>n)||n!=v.size())throw std::invalid_argument("0D checkpoint state shape mismatch");
        for(double& x:v)if(!(s>>x)||!std::isfinite(x))throw std::invalid_argument("Nonfinite or truncated 0D checkpoint");
    }
    for(double v:next.v)if(v<-1e-9)throw std::invalid_argument("Negative checkpoint volume");
    for(double q:next.qforward)if(q<0)throw std::invalid_argument("Negative forward-flow checkpoint value");
    for(auto i:ports_)if(std::abs(next.p[i]-cfg.nodes[i].pext)>1e-6+1e-7*std::abs(cfg.nodes[i].pext))
        throw std::invalid_argument("0D checkpoint boundary mismatch");
    s>>std::ws;if(!s.eof())throw std::invalid_argument("Trailing 0D checkpoint data");
    cfg_=std::move(cfg);state_=std::move(next);time_=t;external_=ext;last_substeps_=0;
}
void Cardio0DAdapter::validate_checkpoint_time(double t)const {
    if(t!=time_)throw std::invalid_argument("0D checkpoint clock differs from coupling clock");
}
double Cardio0DAdapter::storage_change_m3() const {
    return m3_per_ml*(std::accumulate(state_.v.begin(),state_.v.end(),0.0)-initial_volume_);
}
} // namespace eon::cardio::coupling
