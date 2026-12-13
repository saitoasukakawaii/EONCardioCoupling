#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eonsim/fsi_domains.hpp>
#include <petscsys.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
eon::cardio::Config reservoir(){
    using namespace eon::cardio;
    Config c;Node port;port.name="port";port.activation=Activation::pressure;port.pext=1./pa_per_mmhg;
    Node store;store.name="store";store.ep=1e-8;store.v0=1e6;store.vinit=store.v0+port.pext/store.ep;
    c.nodes={port,store};
    Branch b;b.name="link";b.from="store";b.to="port";b.r=1e-8;c.branches={b};return c;
}
int main(int argc,char** argv){
    if(argc!=3){std::cerr<<"usage: test_eonsim_fsi_adapter case.yaml workspace\n";return 2;}
    const fs::path input=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    int rank=0,size=0,status=0;MPI_Comm comm=PETSC_COMM_WORLD;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        auto cfg=eonsim::read_config(input);
        if(rank==0){
            fs::create_directories(root);
            auto mesh=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(mesh,size,root/"partition");
        }
        MPI_Barrier(comm);
        auto mesh=std::make_shared<const eonsim::MeshPartition>(eonsim::read_partition(root/"partition",rank,size));
        EonSimFsiAdapter native(comm,mesh,cfg,1,root/"trials");
        auto a=native.clone(),b=native.clone();
        const auto va=a->advance(0,.004,{.2}),vb=b->advance(0,.004,{.2});
        require(va==vb&&native.time_s()==0&&native.checkpoint_directory().empty(),"native trial replay and clone isolation");
        auto& aa=dynamic_cast<EonSimFsiAdapter&>(*a);
        const auto old_path=aa.checkpoint_directory();
        auto later=aa.clone();later->advance(.004,.003,{.1});
        require(aa.time_s()==.004&&aa.checkpoint_directory()==old_path&&
                dynamic_cast<const EonSimFsiAdapter&>(*later).checkpoint_directory()!=old_path,"immutable accepted native generation");
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(native.clone());
        m.push_back(std::make_unique<Cardio0DAdapter>(reservoir(),std::vector<std::string>{"port"},.002));
        Coupler c(std::move(m),{{"fsi_port",{{0,0},{1,0}},1.}});
        Options opt;opt.pressure_scale_pa=1;opt.flow_scale_m3_s=.01;
        opt.abs_flow_tol=1e-10;opt.rel_flow_tol=1e-8;opt.fd_relative_step=1e-5;
        std::ofstream csv;if(rank==0){
            csv.open(root/"exchange.csv");
            csv<<"time_s,pressure_pa,fs_in_m3,zero_in_m3,volume_before_m3,volume_after_m3,outward_work_j,zero_storage_m3\n"<<std::setprecision(17);
        }
        for(double h:{.004,.003}){
            const auto r=c.step(h,opt);
            const auto& f=dynamic_cast<const EonSimFsiAdapter&>(c.model(0));
            const auto& z=dynamic_cast<const Cardio0DAdapter&>(c.model(1));
            const auto& x=*f.exchange();
            const double port=r.inward_volume_m3[0][0],other=r.inward_volume_m3[1][0];
            require(f.time_s()==c.time_s()&&std::abs(port+other)<1e-10&&
                    port==-x.outward_volume_m3&&
                    std::abs(x.outward_pressure_work_j+x.pressure_pa*port)<1e-12,
                    "native FSI pressure-work and volume sign");
            require(std::abs(x.volume_after_m3-x.volume_before_m3-port)<5e-7+.03*std::abs(port),
                    "native ALE secant inventory audit");
            if(rank==0)csv<<c.time_s()<<','<<r.pressure_pa[0]<<','<<port<<','<<other<<','
                <<x.volume_before_m3<<','<<x.volume_after_m3<<','<<x.outward_pressure_work_j<<','<<z.storage_change_m3()<<'\n';
        }
        if(rank==0){csv.close();require(bool(csv),"native exchange CSV write");std::cout<<"native 0D/FSI fixed port checks passed, ranks="<<size<<'\n';}
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int result=0;MPI_Allreduce(&status,&result,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return result;
}
