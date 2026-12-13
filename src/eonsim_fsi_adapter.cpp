#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eonsim/time_step.hpp>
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
namespace eon::cardio::coupling {
namespace {
namespace fs=std::filesystem;
void mpi(int rc){if(rc!=MPI_SUCCESS)throw std::runtime_error("FSI coupling MPI failure");}
void require_all(MPI_Comm comm,bool ok,const char* error){
    int local=ok?1:0,global=0;mpi(MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MIN,comm));
    if(!global)throw std::invalid_argument(error);
}
void agree(MPI_Comm comm,const std::vector<double>& x){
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
    MPI_Comm comm;int rank=0,ranks=0,tag=0;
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
    eonsim::Config cfg,int tag,fs::path root):ctx_(std::make_shared<Context>()){
    if(comm==MPI_COMM_NULL)throw std::invalid_argument("Null FSI communicator");
    auto& c=*ctx_;c.comm=comm;c.mesh=std::move(mesh);c.cfg=std::move(cfg);c.tag=tag;
    mpi(MPI_Comm_rank(comm,&c.rank));mpi(MPI_Comm_size(comm,&c.ranks));
    require_all(comm,c.mesh&&c.mesh->rank==c.rank&&c.mesh->ranks==c.ranks&&tag>0&&
        c.cfg.is(eonsim::PhysicsModel::fsi)&&c.cfg.restart.empty()&&c.cfg.checkpoint.empty()&&
        !c.cfg.fsi.external_window&&!root.empty()&&c.cfg.fsi.elastic&&
        !c.cfg.fsi.domains.solid_mesh.empty()&&c.cfg.fsi.domains.pressure_tags==std::vector<int>{tag}&&
        !c.mesh->reference_projection&&c.cfg.time_integration.scheme==eonsim::TimeScheme::backward_euler,
        "Invalid initial FSI adapter context");
    agree(comm,{double(tag),c.cfg.fsi.dt,double(c.cfg.fsi.steps)});
    std::string path,error;
    if(c.rank==0)try{auto abs=fs::absolute(root);fs::create_directories(abs);path=fs::canonical(abs).string();}
    catch(const std::exception& e){error=e.what();}
    error=share_string(comm,c.rank,std::move(error));if(!error.empty())throw std::runtime_error(error);
    c.root=fs::path(share_string(comm,c.rank,std::move(path)));
    std::uint64_t local=0;bool ok=true;
    try{local=eonsim::fsi_external_checkpoint_signature(*c.mesh,c.cfg,c.tag);}
    catch(const std::exception&){ok=false;}
    require_all(comm,ok,"Could not establish native FSI checkpoint identity");
    c.signatures.resize(static_cast<std::size_t>(c.ranks));
    mpi(MPI_Allgather(&local,1,MPI_UINT64_T,c.signatures.data(),1,MPI_UINT64_T,comm));
}
std::unique_ptr<Model> EonSimFsiAdapter::clone() const{
    return std::make_unique<EonSimFsiAdapter>(*this);
}
Vector EonSimFsiAdapter::advance(double t,double h,const Vector& p){
    auto& c=*ctx_;
    require_all(c.comm,p.size()==1&&std::isfinite(t)&&t==time_&&
        std::isfinite(h)&&h>0&&std::isfinite(t+h)&&t+h>t&&
        std::isfinite(p.front())&&step_<1000000000,"Invalid external FSI interval or pressure");
    agree(c.comm,{t,h,p[0],double(step_)});
    const auto candidate=c.candidate();
    auto cfg=c.cfg;
    cfg.fsi.external_window=eonsim::FsiExternalWindow{c.tag,step_,t,h,p[0]};
    cfg.fsi.output_interval=0;cfg.fsi.pressure_face_history=false;cfg.fsi.checkpoint_interval=1;
    cfg.output=candidate/"field.vtu";cfg.restart=checkpoint_;
    cfg.checkpoint=candidate/"checkpoint";cfg.stop_after=step_+1;
    eonsim::FsiResult r;
    try{r=eonsim::solve_fsi(c.comm,*c.mesh,cfg);}
    catch(const eonsim::StepRejected& e){throw TrialFailure(std::string("Native FSI rejected: ")+e.what());}
    const bool valid=r.external_exchange&&r.external_exchange->step==step_+1&&
        r.external_exchange->tag==c.tag&&r.external_exchange->start_s==t&&
        r.external_exchange->end_s==t+h&&r.external_exchange->dt_s==h&&
        r.external_exchange->pressure_pa==p[0]&&r.external_exchange->area_m2>0&&
        std::isfinite(r.external_exchange->outward_volume_m3)&&
        std::isfinite(r.external_exchange->outward_pressure_work_j)&&
        std::isfinite(r.external_exchange->volume_before_m3)&&
        std::isfinite(r.external_exchange->volume_after_m3);
    require_all(c.comm,valid,"Native FSI exchange receipt mismatch");
    const auto x=*r.external_exchange;
    agree(c.comm,{x.outward_volume_m3,x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3});
    // Allocation/validation precedes publishing the local accepted descriptor.
    Vector v{-x.outward_volume_m3};
    auto generation=c.published(candidate);
    checkpoint_.swap(generation);exchange_=x;time_=t+h;++step_;
    return v;
}
std::string EonSimFsiAdapter::checkpoint() const{
    const auto& c=*ctx_;
    std::ostringstream out;out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"EONFSI 1 "<<c.ranks<<' '<<c.tag<<' '<<step_<<' '<<time_<<' '
       <<c.cfg.fsi.dt<<' '<<c.cfg.fsi.steps<<' '<<c.signatures.size()<<' ';
    for(auto x:c.signatures)out<<x<<' ';
    const auto relative=checkpoint_.empty()?fs::path{}:checkpoint_.lexically_relative(c.root);
    if(step_>0&&(!generation_relative(relative)||!exchange_))
        throw std::logic_error("Incomplete accepted FSI checkpoint");
    out<<std::quoted(relative.generic_string())<<' '<<bool(exchange_)<<' ';
    if(exchange_){
        const auto& x=*exchange_;
        out<<x.step<<' '<<x.tag<<' ';
        for(double v:{x.start_s,x.end_s,x.dt_s,x.pressure_pa,x.area_m2,x.outward_flow_m3_s,
                      x.outward_volume_m3,x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3})
            out<<v<<' ';
    }
    return out.str();
}
void EonSimFsiAdapter::restore_checkpoint(const std::string& payload){
    auto& c=*ctx_;
    // A collective model may not recover from a rank-divergent command.
    const auto shared=share_string(c.comm,c.rank,payload);
    require_all(c.comm,shared==payload,"FSI checkpoint payload differs between ranks");
    std::istringstream in(payload);in.imbue(std::locale::classic());
    std::string magic,path;int version=0,ranks=0,tag=0,step=-1,horizon=0,present=-1;
    double time=0,dt=0;std::size_t n=0;
    if(!(in>>magic>>version>>ranks>>tag>>step>>time>>dt>>horizon>>n)||
       magic!="EONFSI"||version!=1||ranks!=c.ranks||tag!=c.tag||step<0||step>=1000000000||
       !std::isfinite(time)||time<0||time>c.cfg.fsi.dt*c.cfg.fsi.steps||
       dt!=c.cfg.fsi.dt||horizon!=c.cfg.fsi.steps||n!=c.signatures.size()||
       (step==0)!=(time==0))
        throw std::invalid_argument("Incompatible FSI checkpoint");
    for(auto expected:c.signatures){std::uint64_t actual=0;
        if(!(in>>actual)||actual!=expected)throw std::invalid_argument("FSI mesh or physics identity mismatch");}
    if(!(in>>std::quoted(path)>>present)||(present!=0&&present!=1)||(present!=0)!=(step>0)||
       (step==0)!=path.empty())
        throw std::invalid_argument("Invalid FSI checkpoint descriptor");
    std::optional<eonsim::FsiExternalExchange> next_exchange;
    fs::path generation;
    if(present){
        eonsim::FsiExternalExchange x;
        if(!(in>>x.step>>x.tag>>x.start_s>>x.end_s>>x.dt_s>>x.pressure_pa>>x.area_m2
              >>x.outward_flow_m3_s>>x.outward_volume_m3>>x.outward_pressure_work_j
              >>x.volume_before_m3>>x.volume_after_m3)||
           x.step!=step||x.tag!=tag||x.end_s!=time||x.start_s<0||x.dt_s<=0||
           x.start_s+x.dt_s!=time||x.area_m2<=0||x.volume_before_m3<=0||x.volume_after_m3<=0)
            throw std::invalid_argument("Invalid FSI checkpoint exchange");
        for(double v:{x.start_s,x.end_s,x.dt_s,x.pressure_pa,x.area_m2,x.outward_flow_m3_s,
                      x.outward_volume_m3,x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3})
            if(!std::isfinite(v))throw std::invalid_argument("Nonfinite FSI checkpoint exchange");
        if(x.outward_volume_m3!=x.dt_s*x.outward_flow_m3_s||
           x.outward_pressure_work_j!=x.pressure_pa*x.outward_volume_m3)
            throw std::invalid_argument("Inconsistent FSI checkpoint exchange");
        next_exchange=x;
    }
    in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing FSI checkpoint data");
    if(present){
        generation=c.resolve(fs::path(path));
        // Native HDF5 rank data, sizes, signatures and clocks are checked
        // collectively without running a nonlinear solve or changing files.
        eonsim::validate_fsi_external_checkpoint(c.comm,*c.mesh,c.cfg,c.tag,generation,step,time);
    }
    checkpoint_.swap(generation);exchange_=next_exchange;time_=time;step_=step;
}
void EonSimFsiAdapter::validate_checkpoint_time(double t) const{
    if(t!=time_)throw std::invalid_argument("FSI checkpoint clock differs from coupled clock");
}
}
