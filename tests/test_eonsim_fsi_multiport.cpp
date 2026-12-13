#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <eonsim/fsi_domains.hpp>
#include <petscsys.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
void require(bool x,const char* s){if(!x)throw std::runtime_error(s);}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    const auto casefile=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        auto cfg=eonsim::read_config(casefile);
        int ready=1;
        if(rank==0)try{
            fs::create_directories(root);
            auto mesh=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(mesh,size,root/"partition");
        }catch(const std::exception& e){std::cerr<<e.what()<<'\n';ready=0;}
        MPI_Bcast(&ready,1,MPI_INT,0,comm);require(ready==1,"partition failed");
        auto mesh=std::make_shared<const eonsim::MeshPartition>(eonsim::read_partition(root/"partition",rank,size));
        auto native=[&](){return std::make_unique<EonSimFsiAdapter>(comm,mesh,cfg,std::vector<int>{1,7},root/"trials");};
        auto a=native(),b=native(),c=native();
        require(a->port_count()==2&&a->port_tags()==std::vector<int>{1,7},"ordered pressure ports");
        const double h=.004;const Vector p{.2,.1};
        auto q=a->advance(0,h,p),q0=b->advance(0,h,{p[0]+.01,p[1]}),q1=c->advance(0,h,{p[0],p[1]+.01});
        require(a->exchanges().size()==2&&!a->exchange(),"multiport exchange shape");
        for(std::size_t i=0;i<2;++i){
            const auto& x=a->exchanges()[i];
            require(x.tag==a->port_tags()[i]&&x.pressure_pa==p[i]&&q[i]==-x.outward_volume_m3&&
                    std::abs(x.area_m2-.5)<1e-12,"split face tag, area, pressure and sign");
            require(std::abs(x.outward_pressure_work_j+p[i]*q[i])<1e-15,"port work identity");
        }
        require(std::abs(q0[0]-q[0])>1e-13&&std::abs(q1[1]-q[1])>1e-13,
                "independent pressure diagonal response");
        require(std::abs(q0[1]-q[1])>1e-13&&std::abs(q1[0]-q[0])>1e-13,
                "cross-port response must not be dropped");
        auto saved=a->checkpoint();auto resumed=native();resumed->restore_checkpoint(saved);
        require(resumed->checkpoint()==saved,"multiport checkpoint roundtrip");
        auto u=a->advance(h,.003,p),v=resumed->advance(h,.003,p);
        require(u==v,"multiport native checkpoint replay");
        auto make=[&](){
            std::vector<std::unique_ptr<Model>> m;m.push_back(native());
            m.push_back(std::make_unique<Resistor>(100.,.2));
            m.push_back(std::make_unique<Resistor>(100.,.1));
            return Coupler(std::move(m),{{"p1",{{0,0},{1,0}},.2},{"p7",{{0,1},{2,0}},.1}});
        };
        auto coupled=make(),again=make();Options o;
        o.pressure_scale_pa=1.;o.flow_scale_m3_s=.01;o.abs_flow_tol=1e-10;
        o.rel_flow_tol=1e-8;o.fd_relative_step=1e-5;
        std::ofstream out;
        if(rank==0){out.open(root/"multiport.csv");out<<std::setprecision(17)
            <<"time_s,p1_pa,p7_pa,in1_m3,in7_m3,other1_m3,other7_m3,volume_before_m3,volume_after_m3,work1_j,work7_j\n";}
        for(double dt:{h,.003}){
            if(coupled.time_s()>0){std::stringstream cp;coupled.save_checkpoint(cp);again.load_checkpoint(cp);}
            auto r=coupled.step(dt,o);
            if(dt!=h){
                const auto other=again.step(dt,o);
                require(other.pressure_pa==r.pressure_pa&&other.inward_volume_m3==r.inward_volume_m3,
                        "coupled two-port replay");
            }
            const auto& model=dynamic_cast<const EonSimFsiAdapter&>(coupled.model(0));
            const auto& x=model.exchanges();
            require(x.size()==2&&x[0].volume_before_m3==x[1].volume_before_m3&&
                    x[0].volume_after_m3==x[1].volume_after_m3,"shared native inventory");
            for(std::size_t i=0;i<2;++i)require(std::abs(r.inward_volume_m3[0][i]+r.inward_volume_m3[i+1][0])<1e-10,
                                             "junction balance");
            const double sum=std::accumulate(r.inward_volume_m3[0].begin(),r.inward_volume_m3[0].end(),0.);
            require(std::abs(x[0].volume_after_m3-x[0].volume_before_m3-sum)<5e-7+.03*std::abs(sum),
                    "shared native secant inventory");
            if(rank==0)out<<r.end_s<<','<<r.pressure_pa[0]<<','<<r.pressure_pa[1]<<','
                <<r.inward_volume_m3[0][0]<<','<<r.inward_volume_m3[0][1]<<','
                <<r.inward_volume_m3[1][0]<<','<<r.inward_volume_m3[2][0]<<','
                <<x[0].volume_before_m3<<','<<x[0].volume_after_m3<<','
                <<x[0].outward_pressure_work_j<<','<<x[1].outward_pressure_work_j<<'\n';
        }
        if(rank==0){out.close();require(bool(out),"multiport evidence write");
            std::cout<<"native multiport pressure response: "<<(q0[0]-q[0])/.01<<' '<<(q1[0]-q[0])/.01
                     <<' '<<(q0[1]-q[1])/.01<<' '<<(q1[1]-q[1])/.01<<'\n';}
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int result=0;MPI_Allreduce(&status,&result,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return result;
}
