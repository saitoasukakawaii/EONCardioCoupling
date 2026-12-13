#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eonsim/fsi_domains.hpp>
#include <petscsys.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
void require(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
void near(double a,double b,double tol,const char* msg){
    require(std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=tol*(1+std::abs(b)),msg);
}
// Independent current polygon integration. Does not use the coupling ALE
// header or EONSim's production geometry/face flux routine.
std::array<double,6> observations(const eonsim::MeshPartition& mesh,const eonsim::FsiResult& result,MPI_Comm comm){
    std::array<double,6> local{},global{};
    const auto& velocity=result.fields.at(0).values;
    require(result.fields.at(0).name=="velocity"&&result.fields.at(0).components==3,"native velocity field");
    for(const auto& f:mesh.boundary)if(f.physical_tag==1||f.physical_tag==2){
        const auto k=static_cast<std::size_t>(f.physical_tag-1);
        const auto& a=result.current_mesh.nodes[f.nodes[0]].position;
        const auto& b=result.current_mesh.nodes[f.nodes[1]].position;
        const auto& c=result.current_mesh.nodes[f.nodes[2]].position;
        const auto& a0=mesh.nodes[f.nodes[0]].position;
        const auto& b0=mesh.nodes[f.nodes[1]].position;
        const auto& c0=mesh.nodes[f.nodes[2]].position;
        const double area=.5*std::abs((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]));
        const double original=.5*std::abs((b0[1]-a0[1])*(c0[2]-a0[2])-(b0[2]-a0[2])*(c0[1]-a0[1]));
        double u=0.;
        for(auto node:f.nodes){
            require(mesh.nodes[node].position[0]==result.current_mesh.nodes[node].position[0],"normal cap displacement");
            u+=velocity[3*node]/3.;
        }
        local[3*k]+=area;local[3*k+1]+=original;
        local[3*k+2]+=(k==0?-1.:1.)*area*u;
    }
    MPI_Allreduce(local.data(),global.data(),6,MPI_DOUBLE,MPI_SUM,comm);
    return global;
}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    const auto file=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        auto cfg=eonsim::read_config(file);cfg.fsi.external_normal_axes={{1,0},{2,0}};
        int prepared=1;
        if(rank==0)try{
            fs::create_directories(root);
            auto full=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(full,size,root/"partition");
        }catch(const std::exception& e){std::cerr<<e.what()<<'\n';prepared=0;}
        MPI_Bcast(&prepared,1,MPI_INT,0,comm);require(prepared==1,"partition failed");
        auto mesh=std::make_shared<const eonsim::MeshPartition>(eonsim::read_partition(root/"partition",rank,size));
        EonSimFsiAdapter adapter(comm,mesh,cfg,std::vector<int>{1,2},root/"trials");
        const Vector pressure{.2,.1};const double h=.004;
        auto direct=cfg;direct.checkpoint=root/"direct";direct.output=root/"direct.vtu";direct.stop_after=1;
        direct.fsi.external_window=eonsim::FsiExternalWindow{0,0,0.,h,0.,{{1,pressure[0]},{2,pressure[1]}}};
        const auto result=eonsim::solve_fsi(comm,*mesh,direct);
        const auto raw=observations(*mesh,result,comm);
        auto flux=adapter.advance(0.,h,pressure);
        auto exact_cfg=cfg;exact_cfg.fsi.external_exact_port_tangent=true;
        EonSimFsiAdapter exact(comm,mesh,exact_cfg,std::vector<int>{1,2},root/"trials");
        EonSimFsiAdapter reference(comm,mesh,cfg,std::vector<int>{1,2},root/"trials");
        std::ofstream tangent;
        if(rank==0){tangent.open(root/"moving_tangent.csv");tangent<<std::setprecision(17)
            <<"step,row,col,analytic_m3_pa,fd_m3_pa,linear_relative_residual\n";}
        double t=0.;
        for(int step=0;step<2;++step){
            const double dt=step==0?h:.003;
            auto trial=exact.clone();const auto v=trial->advance(t,dt,pressure);
            const auto J=trial->trial_volume_jacobian();
            require(J.size()==2&&J[0].size()==2&&J[1].size()==2,"moving exact derivative shape");
            const auto& native=dynamic_cast<const EonSimFsiAdapter&>(*trial);
            for(std::size_t j=0;j<2;++j){
                auto lo=pressure,hi=pressure;constexpr double d=1e-3;
                lo[j]-=d;hi[j]+=d;
                auto a=reference.clone(),b=reference.clone();
                const auto x=a->advance(t,dt,lo),y=b->advance(t,dt,hi);
                for(std::size_t i=0;i<2;++i){
                    const auto fd=(y[i]-x[i])/(2*d);
                    require(std::isfinite(J[i][j])&&std::abs(J[i][j]-fd)<=1e-10+2e-4*std::abs(fd),
                        "moving exact derivative differs from FD");
                    if(rank==0)tangent<<step+1<<','<<i<<','<<j<<','<<J[i][j]<<','<<fd<<','
                        <<native.trial_tangent_residual()<<'\n';
                }
            }
            require(reference.advance(t,dt,pressure)==v,"moving tangent changed primal");
            exact.restore_checkpoint(trial->checkpoint());t+=dt;
        }
        if(rank==0){tangent.close();require(bool(tangent),"moving tangent evidence write");}
        require(result.external_exchanges.size()==2&&adapter.exchanges().size()==2,"moving port receipt shape");
        double max_area_change=0.;
        std::ofstream out;
        if(rank==0){
            out.open(root/"moving.csv");
            out<<"tag,area_m2,reference_area_m2,raw_out_m3_s,native_out_m3_s,pressure_pa,inward_m3,work_j\n"<<std::setprecision(17);
        }
        for(std::size_t i=0;i<2;++i){
            const auto& x=adapter.exchanges()[i];const auto& y=result.external_exchanges[i];
            require(raw[3*i]>0&&raw[3*i+1]>0&&x.tag==static_cast<int>(i+1),"moving cap identity");
            near(x.area_m2,raw[3*i],2e-12,"independent area");
            near(x.outward_flow_m3_s,raw[3*i+2],2e-12,"independent signed spatial/relative flux");
            near(x.outward_flow_m3_s,y.outward_flow_m3_s,2e-12,"adapter/direct native response");
            near(flux[i],-h*raw[3*i+2],2e-13,"inward exchange sign");
            near(x.outward_pressure_work_j,h*pressure[i]*raw[3*i+2],2e-13,"material pressure work");
            max_area_change=std::max(max_area_change,std::abs(raw[3*i]/raw[3*i+1]-1.));
            if(rank==0)out<<x.tag<<','<<x.area_m2<<','<<raw[3*i+1]<<','<<raw[3*i+2]<<','<<x.outward_flow_m3_s<<','
                <<pressure[i]<<','<<flux[i]<<','<<x.outward_pressure_work_j<<'\n';
        }
        require(max_area_change>1e-8,"moving cap fixture did not exercise area change");
        // No field or checkpoint is published on rejection of a changed
        // geometry policy. A same-policy native replay must reproduce ports.
        auto restored=EonSimFsiAdapter(comm,mesh,cfg,std::vector<int>{1,2},root/"trials");
        restored.restore_checkpoint(adapter.checkpoint());
        auto q1=adapter.advance(h,.003,pressure),q2=restored.advance(h,.003,pressure);
        require(q1==q2,"moving ALE native restart replay");
        auto wrong=cfg;wrong.fsi.external_normal_axes.clear();
        EonSimFsiAdapter incompatible(comm,mesh,wrong,std::vector<int>{1,2},root/"trials");
        bool refused=false;
        try{incompatible.restore_checkpoint(adapter.checkpoint());}catch(const std::invalid_argument&){refused=true;}
        require(refused&&incompatible.time_s()==0.,"changed ALE geometry policy restore rejection");
        if(rank==0){
            out.close();require(bool(out),"moving ALE evidence write");
            std::cout<<"native moving-plane max fractional area change="<<max_area_change<<'\n';
        }
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int global=0;MPI_Allreduce(&status,&global,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return global;
}
