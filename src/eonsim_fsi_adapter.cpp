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
        !c.mesh->reference_projection&&c.cfg.time_integration.scheme==eonsim::TimeScheme::backward_euler&&
        std::all_of(c.cfg.fsi.external_normal_axes.begin(),c.cfg.fsi.external_normal_axes.end(),[&](const auto& item){
            return unique.count(item.first)&&item.second>=0&&item.second<3;
        }),
        "Invalid initial FSI adapter context");
    Vector parameters{c.cfg.fsi.dt,double(c.cfg.fsi.steps)};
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
const std::vector<int>& EonSimFsiAdapter::port_tags()const noexcept{return ctx_->tags;}
std::unique_ptr<Model> EonSimFsiAdapter::clone() const{
    return std::make_unique<EonSimFsiAdapter>(*this);
}
Vector EonSimFsiAdapter::advance(double t,double h,const Vector& p){
    auto& c=*ctx_;
    require_all(c.comm,p.size()==port_count()&&std::isfinite(t)&&t==time_&&
        std::isfinite(h)&&h>0&&std::isfinite(t+h)&&t+h>t&&
        std::all_of(p.begin(),p.end(),[](double x){return std::isfinite(x);})&&
        step_<1000000000,"Invalid external FSI interval or pressure");
    Vector command{t,h,double(step_)};
    command.insert(command.end(),p.begin(),p.end());agree(c.comm,command);
    const auto candidate=c.candidate();
    auto cfg=c.cfg;
    eonsim::FsiExternalWindow window{0,step_,t,h,0.,{}};
    for(std::size_t i=0;i<p.size();++i)window.ports.push_back({c.tags[i],p[i]});
    cfg.fsi.external_window=std::move(window);
    cfg.fsi.output_interval=0;cfg.fsi.pressure_face_history=false;cfg.fsi.checkpoint_interval=1;
    cfg.output=candidate/"field.vtu";cfg.restart=checkpoint_;
    cfg.checkpoint=candidate/"checkpoint";cfg.stop_after=step_+1;
    eonsim::FsiResult r;
    try{r=eonsim::solve_fsi(c.comm,*c.mesh,cfg);}
    catch(const eonsim::StepRejected& e){throw TrialFailure(std::string("Native FSI rejected: ")+e.what());}
    auto next=std::move(r.external_exchanges);
    bool valid=next.size()==p.size();
    Vector v,receipt;
    for(std::size_t i=0;valid&&i<next.size();++i){
        const auto& x=next[i];
        valid=x.step==step_+1&&x.tag==c.tags[i]&&x.start_s==t&&x.end_s==t+h&&x.dt_s==h&&
              x.pressure_pa==p[i]&&x.area_m2>0&&x.volume_before_m3>0&&x.volume_after_m3>0&&
              x.volume_before_m3==next.front().volume_before_m3&&
              x.volume_after_m3==next.front().volume_after_m3&&
              x.outward_volume_m3==h*x.outward_flow_m3_s&&
              x.outward_pressure_work_j==p[i]*x.outward_volume_m3;
        for(double value:{x.area_m2,x.outward_flow_m3_s,x.outward_volume_m3,
                          x.outward_pressure_work_j,x.volume_before_m3,x.volume_after_m3})
            if(!std::isfinite(value))valid=false;
        if(valid){v.push_back(-x.outward_volume_m3);receipt.insert(receipt.end(),
            {x.area_m2,x.outward_flow_m3_s,x.outward_volume_m3,x.outward_pressure_work_j,
             x.volume_before_m3,x.volume_after_m3});}
    }
    require_all(c.comm,valid,"Native FSI exchange receipt mismatch");agree(c.comm,receipt);
    // Allocation/validation precedes publishing the local accepted descriptor.
    auto generation=c.published(candidate);
    std::optional<eonsim::FsiExternalExchange> single;
    if(next.size()==1)single=next.front();
    checkpoint_.swap(generation);exchanges_.swap(next);exchange_=single;time_=t+h;++step_;
    return v;
}
std::string EonSimFsiAdapter::checkpoint() const{
    const auto& c=*ctx_;
    std::ostringstream out;out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    // Preserve the v1 single-port wire format; v2 binds an ordered port list.
    if(c.tags.size()==1)out<<"EONFSI 1 "<<c.ranks<<' '<<c.tags.front()<<' ';
    else{
        out<<"EONFSI 2 "<<c.ranks<<' '<<c.tags.size()<<' ';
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
    if(!(in>>magic>>version>>ranks)||magic!="EONFSI"||ranks!=c.ranks||
       (version!=1&&version!=2))throw std::invalid_argument("Incompatible FSI checkpoint");
    if(version==1){
        int tag=0;
        if(!(in>>tag)||c.tags!=std::vector<int>{tag})throw std::invalid_argument("FSI checkpoint port mismatch");
    }else{
        if(!(in>>n)||n!=port_count()||n<2)throw std::invalid_argument("FSI checkpoint port count mismatch");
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
        if(x.outward_volume_m3!=x.dt_s*x.outward_flow_m3_s||
           x.outward_pressure_work_j!=x.pressure_pa*x.outward_volume_m3||
           (!next.empty()&&(x.start_s!=next.front().start_s||x.dt_s!=next.front().dt_s||
             x.volume_before_m3!=next.front().volume_before_m3||x.volume_after_m3!=next.front().volume_after_m3)))
            throw std::invalid_argument("Inconsistent FSI checkpoint exchange");
        next.push_back(x);
    }
    in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing FSI checkpoint data");
    if(present){
        generation=c.resolve(fs::path(path));
        eonsim::validate_fsi_external_checkpoint(c.comm,*c.mesh,c.cfg,c.tags,generation,step,time);
    }
    std::optional<eonsim::FsiExternalExchange> single;
    if(next.size()==1)single=next.front();
    checkpoint_.swap(generation);exchanges_.swap(next);exchange_=single;time_=time;step_=step;
}
void EonSimFsiAdapter::validate_checkpoint_time(double t) const{
    if(t!=time_)throw std::invalid_argument("FSI checkpoint clock differs from coupled clock");
}
}
