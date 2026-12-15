#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eoncardiocoupling/csr_field.hpp>
#include "fsi_sparse_inverse.hpp"
#include <eonsim/time_step.hpp>
#include <eonsim/time_integration.hpp>
#include <eoncardiocoupling/time_exchange.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <locale>
#include <sstream>
#include <set>
namespace eon::cardio::coupling {
namespace {
namespace fs=std::filesystem;
void mpi(int rc){if(rc!=MPI_SUCCESS)throw std::runtime_error("FSI coupling MPI failure");}
void require_all(MPI_Comm comm,bool ok,const char* error){
    int local=ok?1:0,global=0;mpi(MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MIN,comm));
    if(!global)throw std::invalid_argument(error);
}
void agree(MPI_Comm comm,const std::vector<double>& x){
    const auto local=static_cast<unsigned long long>(x.size());
    unsigned long long minimum=0,maximum=0;
    mpi(MPI_Allreduce(&local,&minimum,1,MPI_UNSIGNED_LONG_LONG,MPI_MIN,comm));
    mpi(MPI_Allreduce(&local,&maximum,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm));
    if(minimum!=maximum||maximum>static_cast<unsigned long long>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("FSI collective command vector size mismatch");
    Vector low(x.size()),high(x.size());int n=static_cast<int>(x.size());
    mpi(MPI_Allreduce(x.data(),low.data(),n,MPI_DOUBLE,MPI_MIN,comm));
    mpi(MPI_Allreduce(x.data(),high.data(),n,MPI_DOUBLE,MPI_MAX,comm));
    if(low!=high)throw std::invalid_argument("FSI coupling commands differ between ranks");
}
bool numbered(const std::string& name,const std::string& prefix){
    return name.rfind(prefix,0)==0&&name.size()>prefix.size()&&
        std::all_of(name.begin()+prefix.size(),name.end(),[](char c){return c>='0'&&c<='9';});
}
bool generation_relative(const fs::path& path){
    if(path.empty()||path.is_absolute())return false;
    std::vector<std::string> parts;
    for(const auto& x:path)parts.push_back(x.string());
    return parts.size()==3&&numbered(parts[0],"trial-")&&parts[1]=="checkpoint"&&
        numbered(parts[2],"generation_");
}
std::string share_string(MPI_Comm comm,int rank,std::string s){
    unsigned long long n=rank==0?static_cast<unsigned long long>(s.size()):0;
    mpi(MPI_Bcast(&n,1,MPI_UNSIGNED_LONG_LONG,0,comm));
    if(n>static_cast<unsigned long long>(std::numeric_limits<int>::max()))
        throw std::runtime_error("FSI workspace path too long");
    s.resize(static_cast<std::size_t>(n));
    mpi(MPI_Bcast(s.data(),static_cast<int>(n),MPI_CHAR,0,comm));return s;
}
}
struct EonSimFsiAdapter::Context{
    MPI_Comm comm;int rank=0,ranks=0;
    std::vector<int> tags;
    std::shared_ptr<const eonsim::MeshPartition> mesh;
    eonsim::Config cfg;
    fs::path root;unsigned long long counter=0;
    std::vector<std::uint64_t> signatures;
    fs::path resolve(const fs::path& relative){
        // Resolve exactly one concrete generation; reject aliases/symlinks,
        // mutable current pointers, and paths escaping the shared workspace.
        std::string path,error;
        if(rank==0)try{
            if(!generation_relative(relative))throw std::invalid_argument("Invalid native generation descriptor");
            const auto expected=(root/relative).lexically_normal();
            const auto actual=fs::canonical(expected);
            if(actual!=expected||!fs::is_directory(actual)||fs::exists(actual/"current")||
               !fs::is_regular_file(actual/"manifest"))
                throw std::invalid_argument("Invalid immutable native generation");
            path=actual.string();
        }catch(const std::exception& e){error=e.what();}
        error=share_string(comm,rank,std::move(error));
        if(!error.empty())throw std::invalid_argument(error);
        return fs::path(share_string(comm,rank,std::move(path)));
    }
    fs::path published(const fs::path& trial){
        std::string relative,error;
        if(rank==0)try{
            std::ifstream in(trial/"checkpoint"/"current");
            std::string magic,name,extra;
            if(!(in>>magic>>name)||magic!="EONSim_checkpoint_v3"||!numbered(name,"generation_")||(in>>extra))
                throw std::runtime_error("Native trial did not publish a generation");
            relative=(trial.filename()/"checkpoint"/name).generic_string();
        }catch(const std::exception& e){error=e.what();}
        error=share_string(comm,rank,std::move(error));
        if(!error.empty())throw std::runtime_error(error);
        return resolve(fs::path(share_string(comm,rank,std::move(relative))));
    }
    fs::path candidate(){
        // Only rank zero creates names. Broadcast errors before any rank enters
        // the native collective solve. No shell, no overwriting accepted roots.
        std::string name,error;
        if(rank==0)try{
            for(;;){
                if(counter==std::numeric_limits<unsigned long long>::max())
                    throw std::runtime_error("FSI generation counter exhausted");
                auto p=root/("trial-"+std::to_string(++counter));
                if(fs::create_directory(p)){name=p.string();break;}
            }
        }catch(const std::exception& e){error=e.what();}
        error=share_string(comm,rank,std::move(error));
        if(!error.empty())throw std::runtime_error(error);
        return fs::path(share_string(comm,rank,std::move(name)));
    }
};
EonSimFsiAdapter::EonSimFsiAdapter(MPI_Comm comm,std::shared_ptr<const eonsim::MeshPartition> mesh,
    eonsim::Config cfg,int tag,fs::path root):
    EonSimFsiAdapter(comm,std::move(mesh),std::move(cfg),std::vector<int>{tag},std::move(root)){}
EonSimFsiAdapter::EonSimFsiAdapter(MPI_Comm comm,std::shared_ptr<const eonsim::MeshPartition> mesh,
    eonsim::Config cfg,std::vector<int> tags,fs::path root):ctx_(std::make_shared<Context>()){
    if(comm==MPI_COMM_NULL)throw std::invalid_argument("Null FSI communicator");
    auto& c=*ctx_;c.comm=comm;c.mesh=std::move(mesh);c.cfg=std::move(cfg);c.tags=std::move(tags);
    mpi(MPI_Comm_rank(comm,&c.rank));mpi(MPI_Comm_size(comm,&c.ranks));
    const std::set<int> unique(c.tags.begin(),c.tags.end());
    require_all(comm,c.mesh&&c.mesh->rank==c.rank&&c.mesh->ranks==c.ranks&&!c.tags.empty()&&
        unique.size()==c.tags.size()&&*unique.begin()>0&&
        c.tags.size()<=(static_cast<std::size_t>(std::numeric_limits<int>::max())-3)/10&&
        c.cfg.is(eonsim::PhysicsModel::fsi)&&c.cfg.restart.empty()&&c.cfg.checkpoint.empty()&&
        !c.cfg.fsi.external_window&&!root.empty()&&c.cfg.fsi.elastic&&
        !c.cfg.fsi.domains.solid_mesh.empty()&&c.cfg.fsi.domains.pressure_tags==c.tags&&
        !c.mesh->reference_projection&&
        (c.cfg.time_integration.scheme==eonsim::TimeScheme::backward_euler||
         c.cfg.time_integration.scheme==eonsim::TimeScheme::bdf2||
         (c.cfg.time_integration.scheme==eonsim::TimeScheme::generalized_alpha&&!c.cfg.fsi.svfsi_time_integration))&&
        std::all_of(c.cfg.fsi.external_normal_axes.begin(),c.cfg.fsi.external_normal_axes.end(),[&](const auto& item){
            return unique.count(item.first)&&item.second>=0&&item.second<3;
        }),
        "Invalid initial FSI adapter context");
    require_all(comm,!c.cfg.fsi.external_exact_port_tangent||
        c.tags.size()<=32,
        "Exact FSI port tangent supports at most 32 ports");
    require_all(comm,!c.cfg.fsi.external_tangent_block_pc||c.cfg.fsi.external_exact_port_tangent,
        "Block tangent PC requires exact FSI port tangent");
    Vector parameters{c.cfg.fsi.dt,double(c.cfg.fsi.steps),double(c.cfg.time_integration.scheme),
        c.cfg.time_integration.rho_infinity,double(c.cfg.fsi.external_exact_port_tangent),double(c.cfg.fsi.external_tangent_block_pc)};
    for(int tag:c.tags){
        const auto it=c.cfg.fsi.external_normal_axes.find(tag);
        parameters.insert(parameters.end(),{double(tag),it==c.cfg.fsi.external_normal_axes.end()?-1.:double(it->second)});
    }
    agree(comm,parameters);
    std::string path,error;
    if(c.rank==0)try{auto abs=fs::absolute(root);fs::create_directories(abs);path=fs::canonical(abs).string();}
    catch(const std::exception& e){error=e.what();}
    error=share_string(comm,c.rank,std::move(error));if(!error.empty())throw std::runtime_error(error);
    c.root=fs::path(share_string(comm,c.rank,std::move(path)));
    std::uint64_t local=0;bool ok=true;
    try{local=eonsim::fsi_external_checkpoint_signature(*c.mesh,c.cfg,c.tags);}
    catch(const std::exception&){ok=false;}
    require_all(comm,ok,"Could not establish native FSI checkpoint identity");
    c.signatures.resize(static_cast<std::size_t>(c.ranks));
    mpi(MPI_Allgather(&local,1,MPI_UINT64_T,c.signatures.data(),1,MPI_UINT64_T,comm));
}
std::size_t EonSimFsiAdapter::port_count() const noexcept{return ctx_->tags.size();}
bool EonSimFsiAdapter::supports_external_fields()const noexcept{
    const auto& c=*ctx_;
    return c.ranks==1&&c.cfg.time_integration.scheme==eonsim::TimeScheme::backward_euler&&
           c.cfg.fsi.external_normal_axes.empty();
}
const std::vector<int>& EonSimFsiAdapter::port_tags()const noexcept{return ctx_->tags;}
std::unique_ptr<Model> EonSimFsiAdapter::clone() const{
    auto copy=std::make_unique<EonSimFsiAdapter>(*this);
    copy->trial_jacobian_.clear();copy->trial_tangent_residual_=0.;copy->trial_action_calls_=0;copy->trial_pc_calls_=0;copy->trial_iterations_=0;
    return copy;
}
Vector EonSimFsiAdapter::advance(double t,double h,const Vector& p){
    return advance_waveform(t,h,{p,p,Waveform::held});
}
Vector EonSimFsiAdapter::advance_waveform(double t,double h,const PressureWaveform& wave){
    return advance_impl(t,h,wave,nullptr);
}
Vector EonSimFsiAdapter::accept_fields(double t,double h,const Vector& p,const Vector& state){
    return advance_impl(t,h,{p,p,Waveform::held},&state);
}
Vector EonSimFsiAdapter::advance_impl(double t,double h,const PressureWaveform& wave,const Vector* external_state){
    auto& c=*ctx_;const auto& p=wave.end_pa;
    const bool external=external_state!=nullptr;
    if(external){
        if(c.ranks!=1||c.cfg.time_integration.scheme!=eonsim::TimeScheme::backward_euler||
           !c.cfg.fsi.external_normal_axes.empty()||wave.kind!=Waveform::held||
           external_state->empty()||external_state->size()>2048||
           !std::all_of(external_state->begin(),external_state->end(),[](double v){return std::isfinite(v);}))
            throw std::invalid_argument("Unsupported external FSI candidate acceptance");
    }
    require_all(c.comm,p.size()==port_count()&&wave.start_pa.size()==p.size()&&
        (wave.kind==Waveform::held||wave.kind==Waveform::linear)&&
        (wave.kind!=Waveform::held||wave.start_pa==p)&&std::isfinite(t)&&t==time_&&
        std::isfinite(h)&&h>0&&std::isfinite(t+h)&&t+h>t&&
        std::all_of(p.begin(),p.end(),[](double x){return std::isfinite(x);})&&
        std::all_of(wave.start_pa.begin(),wave.start_pa.end(),[](double x){return std::isfinite(x);})&&
        step_<1000000000,"Invalid external FSI interval or pressure");
    Vector command{t,h,double(step_),double(wave.kind)};
    command.insert(command.end(),p.begin(),p.end());
    command.insert(command.end(),wave.start_pa.begin(),wave.start_pa.end());agree(c.comm,command);
    const auto scheme=c.cfg.time_integration.scheme;
    const bool second=step_>0&&scheme!=eonsim::TimeScheme::backward_euler;
    const bool alpha=second&&scheme==eonsim::TimeScheme::generalized_alpha;
    const auto map=eonsim::alpha_parameters(c.cfg.time_integration.rho_infinity,false);
    const double af=alpha?map.alpha_f:1.;
    if(second&&exchanges_.size()!=p.size())throw std::logic_error("Missing accepted FSI integration history");
    if(second&&!alpha&&h>2*exchanges_.front().dt_s)throw TrialFailure("External BDF2 port step ratio exceeds 2");
    const auto candidate=c.candidate();
    auto cfg=c.cfg;
    eonsim::FsiExternalWindow window{0,step_,t,h,0.,{}};
    for(std::size_t i=0;i<p.size();++i)window.ports.push_back({c.tags[i],p[i],wave.kind==Waveform::linear?std::optional<double>(wave.start_pa[i]):std::nullopt});
    cfg.fsi.external_window=std::move(window);
    if(external){
        cfg.fsi.external_exact_port_tangent=false;
        cfg.fsi.external_tangent_block_pc=false;
    }
    cfg.fsi.output_interval=0;cfg.fsi.pressure_face_history=false;cfg.fsi.checkpoint_interval=1;
    cfg.output=candidate/"field.vtu";cfg.restart=checkpoint_;
    cfg.checkpoint=candidate/"checkpoint";cfg.stop_after=step_+1;
    eonsim::FsiResult r;
    try{
        r=external?eonsim::accept_fsi_external_fields(c.comm,*c.mesh,cfg,*external_state):
                   eonsim::solve_fsi(c.comm,*c.mesh,cfg);
    }catch(const eonsim::StepRejected& e){throw TrialFailure(std::string("Native FSI rejected: ")+e.what());}
    require_all(c.comm,r.external_field_accepted==external,"Native FSI acceptance path mismatch");
    auto next=std::move(r.external_exchanges);
    bool valid=next.size()==p.size();
    Vector v,receipt;
    for(std::size_t i=0;valid&&i<next.size();++i){
        const auto& x=next[i];
        valid=x.step==step_+1&&x.tag==c.tags[i]&&x.start_s==t&&x.end_s==t+h&&x.dt_s==h&&
              x.pressure_pa==p[i]&&x.area_m2>0&&x.volume_before_m3>0&&x.volume_after_m3>0&&
              x.volume_before_m3==next.front().volume_before_m3&&
              x.volume_after_m3==next.front().volume_after_m3&&x.time_order==(second?2:1)&&
              x.evaluation_s==t+af*h&&x.stage_pressure_pa==((af==1.||wave.kind==Waveform::held)?p[i]:(1.-af)*wave.start_pa[i]+af*p[i]);
        for(double value:{x.area_m2,x.outward_flow_m3_s,x.outward_volume_m3,
                          x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3,
                          x.evaluation_s,x.stage_pressure_pa,x.stage_outward_flow_m3_s,x.integral_rate_m3_s,x.integral_power_w})
            if(!std::isfinite(value))valid=false;
        if(valid)try{
            namespace ti=temporal;
            const double q=x.stage_outward_flow_m3_s,power=x.stage_pressure_pa*q;
            ti::IntegralStep dv=ti::be(h,q),work=ti::be(h,power);
            if(second){
                const auto& old=exchanges_[i];
                const ti::IntegralHistory hv{old.outward_volume_m3,old.integral_rate_m3_s},
                                          hw{old.outward_pressure_work_j,old.integral_power_w};
                if(alpha){
                    dv=ti::generalized_alpha(h,q,map.alpha_m,map.gamma,hv);
                    work=ti::generalized_alpha(h,power,map.alpha_m,map.gamma,hw);
                }else{
                    dv=ti::bdf2(h,old.dt_s,q,hv);work=ti::bdf2(h,old.dt_s,power,hw);
                }
            }else work.increment=x.stage_pressure_pa*dv.increment;
            valid=dv.increment==x.outward_volume_m3&&work.increment==x.outward_pressure_work_j&&
                  dv.rate==x.integral_rate_m3_s&&work.rate==x.integral_power_w&&
                  (alpha||q==x.outward_flow_m3_s);
        }catch(const std::exception&){valid=false;}
        if(valid){v.push_back(-x.outward_volume_m3);receipt.insert(receipt.end(),
            {x.area_m2,x.outward_flow_m3_s,x.outward_volume_m3,x.outward_pressure_work_j,
             x.volume_before_m3,x.volume_after_m3,double(x.time_order),x.evaluation_s,x.stage_pressure_pa,
             x.stage_outward_flow_m3_s,x.integral_rate_m3_s,x.integral_power_w});}
    }
    require_all(c.comm,valid,"Native FSI exchange receipt mismatch");agree(c.comm,receipt);
    auto jacobian=std::move(r.external_inward_volume_jacobian);
    bool tangent_ok=(!external&&c.cfg.fsi.external_exact_port_tangent)?jacobian.size()==p.size():jacobian.empty();
    if(external&&(r.external_tangent_max_relative_residual!=0.||
       r.external_tangent_action_calls||r.external_tangent_pc_calls||r.external_tangent_iterations))
        tangent_ok=false;
    Vector entries;
    for(const auto& row:jacobian){
        if(row.size()!=p.size())tangent_ok=false;
        for(double q:row){if(!std::isfinite(q))tangent_ok=false;entries.push_back(q);}
    }
    if(!std::isfinite(r.external_tangent_max_relative_residual)||r.external_tangent_max_relative_residual<0.)
        tangent_ok=false;
    require_all(c.comm,tangent_ok,"Native FSI exact tangent receipt mismatch");
    entries.push_back(r.external_tangent_max_relative_residual);
    entries.push_back(double(r.external_tangent_action_calls));
    entries.push_back(double(r.external_tangent_pc_calls));entries.push_back(double(r.external_tangent_iterations));
    agree(c.comm,entries);
    // Allocation/validation precedes publishing the local accepted descriptor.
    auto generation=c.published(candidate);
    if(external){
        // Independently reopen the concrete generation before advertising it.
        const auto history=eonsim::validate_fsi_external_checkpoint(c.comm,*c.mesh,c.cfg,c.tags,generation,step_+1,t+h);
        require_all(c.comm,history.empty(),"Unexpected external BE FSI transport history");
    }
    std::optional<eonsim::FsiExternalExchange> single;
    if(next.size()==1)single=next.front();
    checkpoint_.swap(generation);exchanges_.swap(next);exchange_=single;time_=t+h;++step_;
    trial_jacobian_.swap(jacobian);trial_tangent_residual_=r.external_tangent_max_relative_residual;
    trial_action_calls_=r.external_tangent_action_calls;
    trial_pc_calls_=r.external_tangent_pc_calls;trial_iterations_=r.external_tangent_iterations;
    return v;
}
eonsim::FsiExternalFieldEvaluation EonSimFsiAdapter::evaluate_fields(double t,double h,const Vector& p,const Vector& state,bool assess_convergence,bool sparse_tangent)const{
    const auto& c=*ctx_;
    const auto finite=[](const Vector& v){
        return std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});
    };
    if(c.ranks!=1||c.cfg.time_integration.scheme!=eonsim::TimeScheme::backward_euler||
       !c.cfg.fsi.external_normal_axes.empty()||p.size()!=port_count()||
       !std::isfinite(t)||t!=time_||!std::isfinite(h)||h<=0.||
       !std::isfinite(t+h)||t+h<=t||step_<0||step_>=1000000000||
       state.size()>2048||!finite(p)||!finite(state))
        throw std::invalid_argument("Unsupported native full-field probe command");
    auto cfg=c.cfg;
    eonsim::FsiExternalWindow w{0,step_,t,h,0.,{}};
    for(std::size_t k=0;k<p.size();++k)w.ports.push_back({c.tags[k],p[k],std::nullopt});
    cfg.fsi.external_window=std::move(w);
    cfg.fsi.external_exact_port_tangent=false;cfg.fsi.external_tangent_block_pc=false;
    cfg.fsi.output_interval=0;cfg.fsi.pressure_face_history=false;cfg.fsi.checkpoint_interval=1;
    cfg.restart=checkpoint_;cfg.stop_after=step_+1;
    // These paths must remain absent. The native reference returns before
    // the normal solve, time acceptance and checkpoint/output publication.
    cfg.checkpoint=c.root/"full-field-probe-never-write";
    cfg.output=c.root/"full-field-probe-never-write.vtu";
    auto e=eonsim::evaluate_fsi_external_fields(c.comm,*c.mesh,cfg,state,assess_convergence,sparse_tangent);
    const auto n=e.state.size(),m=p.size();
    const auto shape=[&](const Matrix& a,std::size_t rows,std::size_t cols){
        return a.size()==rows&&std::all_of(a.begin(),a.end(),[&](const Vector& row){
            return row.size()==cols&&finite(row);
        });
    };
    using Kind=eonsim::FsiExternalFieldKind;
    const auto valid_kind=[](Kind k){
        return k==Kind::fluid_velocity||k==Kind::fluid_pressure||
               k==Kind::mesh_displacement||k==Kind::solid_velocity;
    };
    if(n==0||n>2048||e.field_kinds.size()!=n||
       !std::all_of(e.field_kinds.begin(),e.field_kinds.end(),valid_kind)||
       (!state.empty()&&e.state!=state)||
       e.accepted_step!=step_||e.start_s!=t||e.dt_s!=h||
       e.residual.size()!=n||e.inward_volume_m3.size()!=m||
       !finite(e.state)||!finite(e.residual)||!finite(e.inward_volume_m3)||
       (sparse_tangent?!e.A.empty()||!e.sparse_A:!shape(e.A,n,n)||bool(e.sparse_A))||
       !shape(e.B,n,m)||!shape(e.C,m,n)||!shape(e.D,m,m))
        throw std::runtime_error("Invalid native full-field probe receipt");
    if(e.sparse_A){
        const auto& a=*e.sparse_A;
        linearization::validate_csr_field(n,a.row_offsets,a.column_indices,a.values);
    }
    if(bool(e.convergence)!=assess_convergence)
        throw std::runtime_error("Missing or unexpected native convergence receipt");
    if(e.convergence){
        const auto& gate=*e.convergence;
        std::size_t rows=0;
        bool passed=true;
        std::set<std::string> names;
        for(const auto& field:gate.fields){
            if(!names.insert(field.name).second||field.equation_rows<0||
               field.constraint_rows!=0||!std::isfinite(field.initial_rms)||field.initial_rms<0.||
               !std::isfinite(field.rms)||field.rms<0.||!std::isfinite(field.limit)||field.limit<=0.||
               field.constraint_max!=0.)
                throw std::runtime_error("Invalid native convergence field receipt");
            rows+=static_cast<std::size_t>(field.equation_rows);
            passed=passed&&field.rms<=field.limit;
        }
        if(names!=std::set<std::string>{"velocity","pressure","mesh","structure"}||
           rows!=n||passed!=gate.passed)
            throw std::runtime_error("Invalid native convergence partition or verdict");
    }
    return e;
}
NativeFsiFieldActions EonSimFsiAdapter::evaluate_field_actions(double t,double h,const Vector& p,const Vector& state,bool reference_inverse)const{
    auto e=evaluate_fields(t,h,p,state);
    NativeFsiFieldActions out;
    out.state=std::move(e.state);
    out.field_kinds=std::move(e.field_kinds);
    out.accepted_step=e.accepted_step;out.start_s=e.start_s;out.dt_s=e.dt_s;
    linearization::DomainBlock block{std::move(e.residual),std::move(e.inward_volume_m3),
        std::move(e.A),std::move(e.B),std::move(e.C),std::move(e.D)};
    out.actions=reference_inverse?
        linearization::make_dense_full_field_reference_pc_actions(std::move(block)):
        linearization::make_dense_full_field_actions(std::move(block));
    return out;
}
NativeFsiFieldActions EonSimFsiAdapter::evaluate_sparse_field_actions(double t,double h,const Vector& p,const Vector& state,bool petsc_inverse)const{
    return evaluate_sparse_field_actions(t,h,p,state,petsc_inverse?NativeFsiSparseInverse::petsc_lu:
        NativeFsiSparseInverse::none);
}
NativeFsiFieldActions EonSimFsiAdapter::evaluate_sparse_field_actions(double t,double h,const Vector& p,const Vector& state,NativeFsiSparseInverse policy)const{
    if(policy!=NativeFsiSparseInverse::none&&policy!=NativeFsiSparseInverse::petsc_lu&&
       policy!=NativeFsiSparseInverse::native_fieldsplit)
        throw std::invalid_argument("Unknown native FSI sparse inverse policy");
    auto e=evaluate_fields(t,h,p,state,false,true);
    NativeFsiFieldActions out;
    out.state=std::move(e.state);out.field_kinds=std::move(e.field_kinds);
    out.accepted_step=e.accepted_step;out.start_s=e.start_s;out.dt_s=e.dt_s;
    auto& a=*e.sparse_A;
    auto csr=std::make_shared<const linearization::CsrFieldMatrix>(
        linearization::CsrFieldMatrix{std::move(a.row_offsets),std::move(a.column_indices),std::move(a.values)});
    out.actions=linearization::make_shared_csr_full_field_actions(
        std::move(e.residual),std::move(e.inward_volume_m3),csr,
        std::move(e.B),std::move(e.C),std::move(e.D));
    if(policy!=NativeFsiSparseInverse::none){
        std::optional<linearization::FsiFieldPartition> fields;
        if(policy==NativeFsiSparseInverse::native_fieldsplit)fields=out.field_partition();
        auto inverse=std::make_shared<detail::FsiSparseInverse>(csr,out.state.size(),std::move(fields));
        out.actions.solve_A=[inverse](const Vector& rhs){return inverse->solve(rhs);};
        out.sparse_inverse_stats=[inverse]{return inverse->stats();};
        out.actions.solve_absolute_tol=detail::FsiSparseInverse::absolute_tol;
        out.actions.solve_relative_tol=detail::FsiSparseInverse::relative_tol;
    }
    return out;
}
linearization::FsiFieldPartition NativeFsiFieldActions::field_partition() const{
    using Kind=eonsim::FsiExternalFieldKind;
    using Group=linearization::FsiFieldGroup;
    if(state.size()!=field_kinds.size()||state.empty())
        throw std::invalid_argument("Invalid native FSI field partition shape");
    std::vector<Group> groups;groups.reserve(field_kinds.size());
    for(const auto kind:field_kinds)switch(kind){
        case Kind::fluid_velocity: groups.push_back(Group::velocity);break;
        case Kind::fluid_pressure: groups.push_back(Group::pressure);break;
        case Kind::mesh_displacement: groups.push_back(Group::mesh);break;
        case Kind::solid_velocity: groups.push_back(Group::structure);break;
        default: throw std::invalid_argument("Unknown native FSI field partition kind");
    }
    return linearization::make_fsi_field_partition(groups);
}
FullFieldInitial NativeFsiFieldActions::scaled_initial(const NativeFsiFieldScales& s) const{
    const auto positive=[](double v){return std::isfinite(v)&&v>0.;};
    for(const auto pair:{s.fluid_velocity,s.fluid_pressure,s.mesh_displacement,s.solid_velocity})
        if(!positive(pair.variable)||!positive(pair.residual))
            throw std::invalid_argument("Invalid native FSI reference scale");
    if(state.empty()||state.size()>2048||field_kinds.size()!=state.size()||
       !std::all_of(state.begin(),state.end(),[](double x){return std::isfinite(x);}))
        throw std::invalid_argument("Invalid native FSI scale layout");
    FullFieldInitial initial;
    initial.state=state;
    initial.variable_scale.reserve(state.size());
    initial.residual_scale.reserve(state.size());
    using Kind=eonsim::FsiExternalFieldKind;
    for(const auto kind:field_kinds){
        NativeFsiScalePair pair;
        switch(kind){
            case Kind::fluid_velocity: pair=s.fluid_velocity;break;
            case Kind::fluid_pressure: pair=s.fluid_pressure;break;
            case Kind::mesh_displacement: pair=s.mesh_displacement;break;
            case Kind::solid_velocity: pair=s.solid_velocity;break;
            default: throw std::invalid_argument("Unknown native FSI independent field kind");
        }
        initial.variable_scale.push_back(pair.variable);
        initial.residual_scale.push_back(pair.residual);
    }
    return initial;
}
std::string EonSimFsiAdapter::checkpoint() const{
    const auto& c=*ctx_;
    std::ostringstream out;out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    // Preserve legacy BE descriptors. v3 adds the ordered temporal receipt,
    // which must match the native accepted HDF5 transport history.
    const bool high=c.cfg.time_integration.scheme!=eonsim::TimeScheme::backward_euler;
    if(c.tags.size()==1&&!high)out<<"EONFSI 1 "<<c.ranks<<' '<<c.tags.front()<<' ';
    else{
        out<<"EONFSI "<<(high?3:2)<<' '<<c.ranks<<' '<<c.tags.size()<<' ';
        for(int tag:c.tags)out<<tag<<' ';
    }
    out<<step_<<' '<<time_<<' '<<c.cfg.fsi.dt<<' '<<c.cfg.fsi.steps<<' '<<c.signatures.size()<<' ';
    for(auto x:c.signatures)out<<x<<' ';
    const auto relative=checkpoint_.empty()?fs::path{}:checkpoint_.lexically_relative(c.root);
    if((step_>0&&(!generation_relative(relative)||exchanges_.size()!=port_count()))||
       (step_==0&&(!relative.empty()||!exchanges_.empty())))
        throw std::logic_error("Incomplete accepted FSI checkpoint");
    out<<std::quoted(relative.generic_string())<<' '<<exchanges_.size()<<' ';
    for(const auto& x:exchanges_){
        out<<x.step<<' '<<x.tag<<' ';
        for(double v:{x.start_s,x.end_s,x.dt_s,x.pressure_pa,x.area_m2,x.outward_flow_m3_s,
                      x.outward_volume_m3,x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3})
            out<<v<<' ';
        if(high)out<<x.time_order<<' '<<x.evaluation_s<<' '<<x.stage_pressure_pa<<' '
                   <<x.stage_outward_flow_m3_s<<' '<<x.integral_rate_m3_s<<' '<<x.integral_power_w<<' ';
    }
    return out.str();
}
void EonSimFsiAdapter::restore_checkpoint(const std::string& payload){
    auto& c=*ctx_;
    const auto shared=share_string(c.comm,c.rank,payload);
    require_all(c.comm,shared==payload,"FSI checkpoint payload differs between ranks");
    std::istringstream in(payload);in.imbue(std::locale::classic());
    std::string magic,path;int version=0,ranks=0,step=-1,horizon=0;
    double time=0,dt=0;std::size_t n=0,present=0;
    const auto scheme=c.cfg.time_integration.scheme;
    const bool high=scheme!=eonsim::TimeScheme::backward_euler;
    if(!(in>>magic>>version>>ranks)||magic!="EONFSI"||ranks!=c.ranks||
       (version!=1&&version!=2&&version!=3)||high!=(version==3))
        throw std::invalid_argument("Incompatible FSI checkpoint");
    if(version==1){
        int tag=0;
        if(!(in>>tag)||c.tags!=std::vector<int>{tag})throw std::invalid_argument("FSI checkpoint port mismatch");
    }else{
        if(!(in>>n)||n!=port_count()||(version==2&&n<2))throw std::invalid_argument("FSI checkpoint port count mismatch");
        for(int expected:c.tags){int tag=0;if(!(in>>tag)||tag!=expected)
            throw std::invalid_argument("FSI checkpoint port order mismatch");}
    }
    if(!(in>>step>>time>>dt>>horizon>>n)||step<0||step>=1000000000||
       !std::isfinite(time)||time<0||time>c.cfg.fsi.dt*c.cfg.fsi.steps||
       dt!=c.cfg.fsi.dt||horizon!=c.cfg.fsi.steps||n!=c.signatures.size()||
       (step==0)!=(time==0))throw std::invalid_argument("Incompatible FSI checkpoint clock");
    for(auto expected:c.signatures){std::uint64_t actual=0;
        if(!(in>>actual)||actual!=expected)throw std::invalid_argument("FSI mesh or physics identity mismatch");}
    if(!(in>>std::quoted(path)>>present)||present!=(step>0?port_count():0)||
       (step==0)!=path.empty())throw std::invalid_argument("Invalid FSI checkpoint descriptor");
    std::vector<eonsim::FsiExternalExchange> next;
    fs::path generation;
    for(std::size_t i=0;i<present;++i){
        eonsim::FsiExternalExchange x;
        if(!(in>>x.step>>x.tag>>x.start_s>>x.end_s>>x.dt_s>>x.pressure_pa>>x.area_m2
              >>x.outward_flow_m3_s>>x.outward_volume_m3>>x.outward_pressure_work_j
              >>x.volume_before_m3>>x.volume_after_m3)||
           x.step!=step||x.tag!=c.tags[i]||x.end_s!=time||x.start_s<0||x.dt_s<=0||
           x.start_s+x.dt_s!=time||x.area_m2<=0||x.volume_before_m3<=0||x.volume_after_m3<=0)
            throw std::invalid_argument("Invalid FSI checkpoint exchange");
        for(double v:{x.start_s,x.end_s,x.dt_s,x.pressure_pa,x.area_m2,x.outward_flow_m3_s,
                      x.outward_volume_m3,x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3})
            if(!std::isfinite(v))throw std::invalid_argument("Nonfinite FSI checkpoint exchange");
        if(high){
            if(!(in>>x.time_order>>x.evaluation_s>>x.stage_pressure_pa>>x.stage_outward_flow_m3_s
                  >>x.integral_rate_m3_s>>x.integral_power_w)||x.time_order!=(step==1?1:2))
                throw std::invalid_argument("Invalid FSI checkpoint temporal receipt");
        }else{
            x.time_order=1;x.evaluation_s=x.end_s;x.stage_pressure_pa=x.pressure_pa;
            x.stage_outward_flow_m3_s=x.outward_flow_m3_s;
            x.integral_rate_m3_s=x.outward_flow_m3_s;x.integral_power_w=x.pressure_pa*x.outward_flow_m3_s;
        }
        for(double q:{x.evaluation_s,x.stage_pressure_pa,x.stage_outward_flow_m3_s,
                      x.integral_rate_m3_s,x.integral_power_w})
            if(!std::isfinite(q))throw std::invalid_argument("Nonfinite FSI temporal receipt");
        const bool alpha=x.time_order==2&&scheme==eonsim::TimeScheme::generalized_alpha;
        const double af=alpha?eonsim::alpha_parameters(c.cfg.time_integration.rho_infinity,false).alpha_f:1.;
        if(x.evaluation_s!=x.start_s+af*x.dt_s||
           (!alpha&&(x.stage_pressure_pa!=x.pressure_pa||x.stage_outward_flow_m3_s!=x.outward_flow_m3_s||
                     x.integral_rate_m3_s!=x.outward_flow_m3_s||x.integral_power_w!=x.pressure_pa*x.outward_flow_m3_s))||
           (x.time_order==1&&(x.outward_volume_m3!=x.dt_s*x.outward_flow_m3_s||
                            x.outward_pressure_work_j!=x.pressure_pa*x.outward_volume_m3))||
           (!next.empty()&&(x.start_s!=next.front().start_s||x.dt_s!=next.front().dt_s||
             x.volume_before_m3!=next.front().volume_before_m3||x.volume_after_m3!=next.front().volume_after_m3)))
            throw std::invalid_argument("Inconsistent FSI checkpoint exchange");
        next.push_back(x);
    }
    in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing FSI checkpoint data");
    if(present){
        generation=c.resolve(fs::path(path));
        const auto native=eonsim::validate_fsi_external_checkpoint(c.comm,*c.mesh,c.cfg,c.tags,generation,step,time);
        Vector expected;
        if(high)for(const auto& x:next)expected.insert(expected.end(),
            {x.outward_volume_m3,x.integral_rate_m3_s,x.outward_pressure_work_j,x.integral_power_w});
        require_all(c.comm,native==expected,"FSI descriptor does not match accepted HDF5 transport history");
    }
    std::optional<eonsim::FsiExternalExchange> single;
    if(next.size()==1)single=next.front();
    checkpoint_.swap(generation);exchanges_.swap(next);exchange_=single;time_=time;step_=step;
    trial_jacobian_.clear();trial_tangent_residual_=0.;trial_action_calls_=0;trial_pc_calls_=0;trial_iterations_=0;
}
void EonSimFsiAdapter::validate_checkpoint_time(double t) const{
    if(t!=time_)throw std::invalid_argument("FSI checkpoint clock differs from coupled clock");
}

namespace {
void validate_full_field_wave(const PressureWaveform& w,std::size_t ports,const Vector& state){
    if(w.kind!=Waveform::held||w.start_pa!=w.end_pa||w.end_pa.size()!=ports||
       state.empty()||state.size()>2048)
        throw std::invalid_argument("Native FSI full-field bridge requires held pressures and a nonempty candidate");
}
}
EonSimFsiFullFieldAdapter::EonSimFsiFullFieldAdapter(const EonSimFsiAdapter& model,NativeFsiFieldScales scales,bool reference_inverse):
    EonSimFsiFullFieldAdapter(model,scales,reference_inverse?
        NativeFsiFieldOperator::dense_reference_lu:NativeFsiFieldOperator::dense_exact){}
EonSimFsiFullFieldAdapter::EonSimFsiFullFieldAdapter(const EonSimFsiAdapter& model,NativeFsiFieldScales scales,NativeFsiFieldOperator policy):
    native_(model.clone()),scales_(scales),operator_policy_(policy){
    using Kind=NativeFsiFieldOperator;
    if(policy!=Kind::dense_exact&&policy!=Kind::dense_reference_lu&&
       policy!=Kind::sparse_exact&&policy!=Kind::sparse_petsc_lu&&policy!=Kind::sparse_native_fieldsplit)
        throw std::invalid_argument("Unknown native FSI operator policy");
    if(!model.supports_external_fields())
        throw std::invalid_argument("Native FSI full-field bridge requires single-rank fixed-port BE");
    for(const auto pair:{scales.fluid_velocity,scales.fluid_pressure,scales.mesh_displacement,scales.solid_velocity})
        if(!std::isfinite(pair.variable)||pair.variable<=0.||
           !std::isfinite(pair.residual)||pair.residual<=0.)
            throw std::invalid_argument("Invalid native FSI full-field bridge scales");
}
const EonSimFsiAdapter& EonSimFsiFullFieldAdapter::native()const noexcept{
    return static_cast<const EonSimFsiAdapter&>(*native_);
}
std::size_t EonSimFsiFullFieldAdapter::port_count()const noexcept{return native().port_count();}
std::unique_ptr<Model> EonSimFsiFullFieldAdapter::clone()const{
    return std::make_unique<EonSimFsiFullFieldAdapter>(native(),scales_,operator_policy_);
}
Vector EonSimFsiFullFieldAdapter::advance(double,double,const Vector&){
    throw std::logic_error("Native FSI full-field bridge has no condensed advance");
}
FullFieldInitial EonSimFsiFullFieldAdapter::field_initial(double t,double h)const{
    // The independent initial field is accepted history, independent of
    // the prescribed pressure. A previous held load (or zero on cold start)
    // only provides a finite pressure command for the read-only probe.
    Vector p(port_count(),0.);
    const auto& history=native().exchanges();
    if(!history.empty()){
        if(history.size()!=p.size())throw std::logic_error("Missing native FSI predictor pressure history");
        for(std::size_t i=0;i<p.size();++i)p[i]=history[i].pressure_pa;
    }
    try{
        const bool sparse=operator_policy_==NativeFsiFieldOperator::sparse_exact||
                          operator_policy_==NativeFsiFieldOperator::sparse_petsc_lu||
                          operator_policy_==NativeFsiFieldOperator::sparse_native_fieldsplit;
        auto e=native().evaluate_fields(t,h,p,{},false,sparse);
        NativeFsiFieldActions descriptor;
        descriptor.state=std::move(e.state);descriptor.field_kinds=std::move(e.field_kinds);
        return descriptor.scaled_initial(scales_);
    }catch(const eonsim::StepRejected& e){throw TrialFailure(std::string("Native FSI predictor rejected: ")+e.what());}
}
linearization::DomainActions EonSimFsiFullFieldAdapter::field_linearization(
    double t,double h,const Vector& x,const PressureWaveform& w)const{
    validate_full_field_wave(w,port_count(),x);
    try{
        using Kind=NativeFsiFieldOperator;
        switch(operator_policy_){
            case Kind::dense_exact: return native().evaluate_field_actions(t,h,w.end_pa,x,false).actions;
            case Kind::dense_reference_lu: return native().evaluate_field_actions(t,h,w.end_pa,x,true).actions;
            case Kind::sparse_exact: return native().evaluate_sparse_field_actions(t,h,w.end_pa,x,false).actions;
            case Kind::sparse_petsc_lu: return native().evaluate_sparse_field_actions(t,h,w.end_pa,x,true).actions;
            case Kind::sparse_native_fieldsplit: return native().evaluate_sparse_field_actions(
                t,h,w.end_pa,x,NativeFsiSparseInverse::native_fieldsplit).actions;
        }
        throw std::logic_error("Invalid native FSI operator policy");
    }catch(const eonsim::StepRejected& e){throw TrialFailure(std::string("Native FSI field trial rejected: ")+e.what());}
}
Vector EonSimFsiFullFieldAdapter::accept_field(double t,double h,const Vector& x,const PressureWaveform& w){
    validate_full_field_wave(w,port_count(),x);
    return static_cast<EonSimFsiAdapter&>(*native_).accept_fields(t,h,w.end_pa,x);
}
std::string EonSimFsiFullFieldAdapter::checkpoint()const{return native().checkpoint();}
void EonSimFsiFullFieldAdapter::restore_checkpoint(const std::string& s){native_->restore_checkpoint(s);}
void EonSimFsiFullFieldAdapter::validate_checkpoint_time(double t)const{native_->validate_checkpoint_time(t);}
}
