#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eonsim/fsi_domains.hpp>
#include <eonsim/time_integration.hpp>
#include <petscsys.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    const auto input=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        auto cfg=eonsim::read_config(input);
        int prepared=1;
        if(rank==0)try{
            fs::create_directories(root);
            auto mesh=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(mesh,size,root/"partition");
        }catch(const std::exception& e){std::cerr<<e.what()<<'\n';prepared=0;}
        MPI_Bcast(&prepared,1,MPI_INT,0,comm);require(prepared,"partition failed");
        auto mesh=std::make_shared<const eonsim::MeshPartition>(eonsim::read_partition(root/"partition",rank,size));
        std::ofstream out;
        if(rank==0){out.open(root/"time.csv");out<<std::setprecision(17)
            <<"scheme,step,t0,t1,h,p0,p1,pstage,stage_q,end_q,volume,work,rate,power,order,eval_time,inventory_before,inventory_after\n";}
        for(const auto scheme:{eonsim::TimeScheme::bdf2,eonsim::TimeScheme::generalized_alpha}){
            auto c=cfg;c.time_integration.scheme=scheme;c.time_integration.rho_infinity=.5;
            const std::string label=scheme==eonsim::TimeScheme::bdf2?"bdf2":"alpha";
            auto make=[&](){return EonSimFsiAdapter(comm,mesh,c,1,root/label);};
            auto adapter=make(),replay=make();
            int k=0;
            double time=0.;
            for(double h:{.004,.003,.005,.004}){
                const double p0=.2+time*3.,p1=.2+(time+h)*3.;
                if(k==2)replay.restore_checkpoint(adapter.checkpoint());
                const auto w=PressureWaveform{{p0},{p1},Waveform::linear};
                auto q=adapter.advance_waveform(time,h,w);
                const auto& x=adapter.exchanges().front();
                require(x.time_order==(k==0?1:2)&&q[0]==-x.outward_volume_m3,"native order and signed exchange");
                if(k>=2){
                    auto z=replay.advance_waveform(time,h,w);
                    const auto& y=replay.exchanges().front();
                    require(z==q&&x.outward_pressure_work_j==y.outward_pressure_work_j&&x.integral_rate_m3_s==y.integral_rate_m3_s,
                            "native high-order restart replay");
                }
                if(rank==0)out<<label<<','<<k+1<<','<<time<<','<<time+h<<','<<h<<','<<p0<<','<<p1<<','
                    <<x.stage_pressure_pa<<','<<x.stage_outward_flow_m3_s<<','<<x.outward_flow_m3_s<<','
                    <<x.outward_volume_m3<<','<<x.outward_pressure_work_j<<','<<x.integral_rate_m3_s<<','
                    <<x.integral_power_w<<','<<x.time_order<<','<<x.evaluation_s<<','
                    <<x.volume_before_m3<<','<<x.volume_after_m3<<'\n';
                time+=h;++k;
            }
            auto incompatible=c;incompatible.time_integration.scheme=eonsim::TimeScheme::backward_euler;
            EonSimFsiAdapter wrong(comm,mesh,incompatible,1,root/(label+"-wrong"));
            bool refused=false;try{wrong.restore_checkpoint(adapter.checkpoint());}catch(const std::invalid_argument&){refused=true;}
            require(refused&&wrong.time_s()==0.,"changed integration scheme rejected");
            if(rank==0)std::cout<<label<<" native stage transport and same-partition replay passed\n";
        }
        if(rank==0){out.close();require(bool(out),"time evidence write");}
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int global=0;MPI_Allreduce(&status,&global,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return global;
}
