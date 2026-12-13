#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eonsim/time_step.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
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
        !c.cfg.fsi.external_window&&!root.empty(),"Invalid initial FSI adapter context");
    agree(comm,{double(tag),c.cfg.fsi.dt,double(c.cfg.fsi.steps)});
    std::string path,error;
    if(c.rank==0)try{auto abs=fs::absolute(root);fs::create_directories(abs);path=fs::canonical(abs).string();}
    catch(const std::exception& e){error=e.what();}
    error=share_string(comm,c.rank,std::move(error));if(!error.empty())throw std::runtime_error(error);
    c.root=fs::path(share_string(comm,c.rank,std::move(path)));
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
    checkpoint_.swap(cfg.checkpoint);exchange_=x;time_=t+h;++step_;
    return v;
}
}
