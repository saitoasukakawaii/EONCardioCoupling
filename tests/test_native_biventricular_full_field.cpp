#include "native_fixture.hpp"
#include "native_phase_grid.hpp"
#include <array>
#include <locale>
#include <sstream>

using namespace native_fixture;
namespace {
constexpr std::array<double,4> phases{.08,.24,.44,.68};
constexpr std::size_t windows=3;
constexpr std::size_t cells=20;

const Cardio0DAdapter& zero(const auto& c,std::size_t k){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(k));
}
const Cardio1DAdapter& one(const auto& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(1));
}
std::vector<std::unique_ptr<Model>> models(const auto& c){
    std::vector<std::unique_ptr<Model>> m;
    for(std::size_t j=0;j<3;++j)m.push_back(c.model(j).clone());
    return m;
}
std::vector<Junction> joints(const Vector& p){
    require(p.size()==4,"biventricular junction count");
    return {{"aorta",{{0,0},{1,0}},p[0]},
        {"distal_artery",{{1,1},{2,0}},p[1]},
        {"proximal_vein",{{2,1},{1,2}},p[2]},
        {"venous_return",{{1,3},{0,1}},p[3]}};
}
std::string checkpoint(const FullFieldCoupler& c){
    std::ostringstream out;c.save_checkpoint(out);return out.str();
}
void near(double a,double b,double abs,const char* msg){
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>abs){
        std::ostringstream out;out<<std::setprecision(17)<<msg<<": "<<a<<" vs "<<b;
        throw std::runtime_error(out.str());
    }
}
void vec(std::ostream& o,const Vector& v,std::size_t count){
    require(v.size()==count,"unexpected evidence shape");
    for(double x:v){require(std::isfinite(x),"nonfinite evidence");o<<','<<x;}
}
void exchanges(std::ostream& o,const std::vector<Vector>& v){
    require(v.size()==3,"unexpected exchange domain count");
    vec(o,v[0],2);vec(o,v[1],4);vec(o,v[2],2);
}
void header(std::ostream& o,const char* prefix,std::size_t count){
    for(std::size_t j=0;j<count;++j)o<<','<<prefix<<j;
}
void zero_rows(std::ostream& o,std::size_t phase,std::size_t k,const char* name,
    const State& old,const State& actual,const State& reference,const Vector& solved,
    std::size_t n,std::size_t m){
    for(const auto* s:{&old,&actual,&reference})
        require(s->p.size()==n&&s->v.size()==n&&s->q.size()==m,"native 0D state shape");
    require(solved.size()==2*n+m,"expected one expanded BE substep");
    for(std::size_t i=0;i<n;++i){
        near(actual.p[i],solved[i],1e-10,"committed native pressure");
        near(actual.v[i],solved[n+i],1e-10,"committed native volume");
        o<<phase<<','<<k<<','<<name<<",node,"<<i<<','<<old.p[i]<<','<<old.v[i]
         <<','<<actual.p[i]<<','<<actual.v[i]<<','<<reference.p[i]<<','<<reference.v[i]<<'\n';
    }
    for(std::size_t i=0;i<m;++i){
        // A closed valve may canonicalize roundoff-sized solved flow to zero.
        near(actual.q[i],solved[2*n+i],1e-9,"committed native branch flow");
        o<<phase<<','<<k<<','<<name<<",branch,"<<i<<','<<old.q[i]<<",0,"
         <<actual.q[i]<<",0,"<<reference.q[i]<<",0\n";
    }
}
}
int main(int argc,char** argv)try{
    if(argc!=4)throw std::invalid_argument("usage: native_biventricular_full_field ledger.csv zero.csv cells.csv");
    std::ofstream ledger(argv[1]),zraw(argv[2]),fraw(argv[3]);
    for(auto* f:{&ledger,&zraw,&fraw}){
        require(bool(*f),"biventricular evidence open");f->imbue(std::locale::classic());*f<<std::setprecision(17);
    }
    ledger<<"phase,k,mode,t0,t1,max_dt1,iterations,internal,restart_replayed";
    for(auto prefix:{"p0_","p1_","pr_"})header(ledger,prefix,4);
    for(auto prefix:{"q_","qr_"})header(ledger,prefix,8);
    header(ledger,"work_",4);ledger<<'\n';
    zraw<<"phase,k,domain,kind,index,x0,y0,x1,y1,xr,yr\n";
    fraw<<"phase,k,vessel,cell,a0,q0,a1,q1,ar,qr\n";

    std::cout<<"Native indexed phase-grid self-test: "<<native_phase_grid::self_test()<<" steps passed\n";
    auto seed=make_coupler();
    Options ro;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    FullFieldOptions fo;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;
    fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    std::size_t warm_steps=0;
    for(std::size_t phase=0;phase<phases.size();++phase){
        // One reduced predecessor trajectory, sampled at fixed cardiac phases.
        // Full-field branches are distinct bounded segments, not an entire beat.
        ro.waveform=Waveform::held;
        // Nominal accumulation (200 * .0004) can leave a ~2.64e-16 s
        // remainder at .08 s. Never pass that interval to native BE.
        const auto grid=native_phase_grid::targets(seed.time_s(),phases[phase],.0004,1e-9);
        for(double target:grid){
            while(seed.time_s()<target){
                const double t=seed.time_s(),h=target-t;
                require(h>=1e-9,"microscopic remainder after phase retry");
                const auto r=seed.step_with_retry(h,1e-9,ro,18);
                require(++warm_steps<10000&&r.start_s==t&&r.end_s>t&&r.end_s<=target&&
                        seed.time_s()==r.end_s,"phase predecessor advancement");
            }
            require(seed.time_s()==target,"indexed phase endpoint");
        }
        require(seed.time_s()==phases[phase],"phase predecessor clock");
        FullFieldCoupler full(models(seed),joints(seed.pressure_pa()),seed.time_s());
        auto restart=full.clone();
        for(std::size_t k=0;k<windows;++k){
            const double t=full.time_s(),maxdt=one(full).network().maxDt();
            const double end=t+std::min(.00015,.2*maxdt),h=end-t;
            require(std::isfinite(maxdt)&&h>0.&&h<.0002&&h<.52*maxdt,"matched BE/FV grid");
            const auto p0=full.pressure_pa();
            const auto h0=zero(full,0).state(),b0=zero(full,2).state();
            const auto f0=one(full).network().committedFields();
            // Independent reduced Newton starts from the SAME accepted state
            // every window; no reuse of full-field residual/tangent/acceptance.
            Coupler ref(models(full),joints(p0),t);
            const bool ramp=k%2!=0;
            fo.waveform=ro.waveform=ramp?Waveform::linear:Waveform::held;
            const bool replay=phase==2&&k==1;
            if(replay){
                std::istringstream in(checkpoint(full));restart.load_checkpoint(in);
                require(checkpoint(restart)==checkpoint(full),"biventricular checkpoint roundtrip");
            }
            const auto r=full.step(h,fo);
            const auto rr=ref.step(h,ro);
            require(full.time_s()==end&&ref.time_s()==end&&r.end_s==end&&rr.end_s==end,
                "biventricular synchronized coupling clock");
            for(std::size_t i=0;i<3;++i){
                full.model(i).validate_checkpoint_time(end);ref.model(i).validate_checkpoint_time(end);
            }
            require(r.field_state.size()==3&&r.newton_iterations>0&&r.max_scaled_internal_residual<=fo.internal_tol,
                "biventricular full-field solve must execute");
            require(one(full).last_native_substeps()==1&&one(ref).last_native_substeps()==1&&
                r.field_state[1].size()==4*cells,"matched one-step native FV grid");
            if(replay){
                const auto again=restart.step(h,fo);
                require(again.pressure_pa==r.pressure_pa&&again.field_state==r.field_state&&
                    again.inward_volume_m3==r.inward_volume_m3&&checkpoint(restart)==checkpoint(full),
                    "biventricular exact restored continuation");
            }
            ledger<<phase<<','<<k<<','<<(ramp?"linear":"held")<<','<<t<<','<<end<<','<<maxdt
                  <<','<<r.newton_iterations<<','<<r.max_scaled_internal_residual<<','<<int(replay);
            vec(ledger,p0,4);vec(ledger,r.pressure_pa,4);vec(ledger,rr.pressure_pa,4);
            exchanges(ledger,r.inward_volume_m3);exchanges(ledger,rr.inward_volume_m3);
            vec(ledger,one(full).last_inward_pressure_work_j(),4);ledger<<'\n';
            zero_rows(zraw,phase,k,"heart",h0,zero(full,0).state(),zero(ref,0).state(),r.field_state[0],8,7);
            zero_rows(zraw,phase,k,"bed",b0,zero(full,2).state(),zero(ref,2).state(),r.field_state[2],4,3);
            const auto f1=one(full).network().committedFields(),fr=one(ref).network().committedFields();
            require(f0.size()==2&&f1.size()==2&&fr.size()==2,"biventricular native vessel count");
            for(std::size_t v=0;v<2;++v){
                const std::string expected=v?"vein":"artery";
                for(const auto* f:{&f0[v],&f1[v],&fr[v]})
                    require(f->label==expected&&f->area.size()==cells&&f->flow.size()==cells,"biventricular FV geometry");
                for(std::size_t i=0;i<cells;++i){
                    const auto j=v*cells+i;
                    require(f1[v].area[i]==r.field_state[1][j]&&
                            f1[v].flow[i]==r.field_state[1][2*cells+j],"committed solved FV cells");
                    fraw<<phase<<','<<k<<','<<v<<','<<i<<','<<f0[v].area[i]<<','<<f0[v].flow[i]
                        <<','<<f1[v].area[i]<<','<<f1[v].flow[i]<<','<<fr[v].area[i]<<','<<fr[v].flow[i]<<'\n';
                }
            }
        }
    }
    ledger.close();zraw.close();fraw.close();
    require(bool(ledger)&&bool(zraw)&&bool(fraw),"biventricular evidence write");
    std::cout<<"Native biventricular phase segments: "<<phases.size()*windows<<" windows, warm steps="<<warm_steps<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
