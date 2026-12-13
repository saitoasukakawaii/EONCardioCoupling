#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eonsim/fsi_domains.hpp>
#include <yaml-cpp/yaml.h>
#include <petscsys.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
using Inventory=std::array<double,3>;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
eon::cardio::Config circulation(){
    using namespace eon::cardio;
    Config c;
    auto port=[](const char* name,double p){
        Node n;n.name=name;n.activation=Activation::pressure;n.pext=p/pa_per_mmhg;return n;
    };
    auto store=[](const char* name,double p){
        Node n;n.name=name;n.ep=2e-5;n.v0=1000.;
        n.vinit=n.v0+p/(pa_per_mmhg*n.ep);return n;
    };
    auto branch=[](const char* name,const char* from,const char* to,double r){
        Branch b;b.name=name;b.from=from;b.to=to;b.r=r;return b;
    };
    // Passive synthetic ring with an initial pressure head, not a calibrated
    // heart or physiological circulation. No prescribed reservoir supplies
    // external mass: the two pressure nodes are interface-only ports.
    c.nodes={port("A",.30),port("V",.10),store("high",.30),store("low",.10)};
    c.branches={branch("proximal","high","A",1e-5),branch("distal","V","low",1e-5),
                branch("internal_return","low","high",1e-4)};
    return c;
}
auto artery(){
    // Same synthetic density/viscosity as the unit-scale FSI fixture.
    return std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1, mu: 1, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: native_artery, sn: 1, tn: 2, L: 0.3, M: 12, R0: 0.25, E: 100, h0: 0.05, Pd: 0.15, inlet: external, outletType: external}
)"));
}
int main(int argc,char** argv){
    if(argc!=3&&argc!=4)return 2;
    const bool reduced=argc==4&&std::string(argv[3])=="petsc-reduced-inexact";
    const bool inexact=reduced||(argc==4&&std::string(argv[3])=="petsc-schur-inexact");
    const bool use_schur=inexact||(argc==4&&std::string(argv[3])=="petsc-schur");
    if(argc==4&&!use_schur)return 2;
    const auto file=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        auto cfg=eonsim::read_config(file);
        require(cfg.fsi.density==1.&&cfg.fsi.viscosity==1.,"unexpected synthetic FSI material");
        int ready=1;
        if(rank==0)try{
            fs::create_directories(root);
            const auto full=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(full,size,root/"partition");
        }catch(const std::exception& e){std::cerr<<e.what()<<'\n';ready=0;}
        MPI_Bcast(&ready,1,MPI_INT,0,comm);require(ready==1,"native multiscale partition");
        auto mesh=std::make_shared<const eonsim::MeshPartition>(eonsim::read_partition(root/"partition",rank,size));
        auto make=[&](bool exact=false){
            std::vector<std::unique_ptr<Model>> m;
            m.push_back(std::make_unique<Cardio0DAdapter>(circulation(),std::vector<std::string>{"A","V"},.001));
            auto vessel=artery();require(vessel->ports().size()==2&&vessel->ports()[0].node==1&&vessel->ports()[1].node==2,"native 1D port mapping");
            m.push_back(std::make_unique<Cardio1DAdapter>(std::move(vessel)));
            auto native_cfg=cfg;native_cfg.fsi.external_exact_port_tangent=exact;
            m.push_back(std::make_unique<EonSimFsiAdapter>(comm,mesh,native_cfg,std::vector<int>{1,7},root/"trials"));
            return Coupler(std::move(m),{{"arterial_0d_1d",{{0,0},{1,0}},.30},
                {"arterial_1d_fsi",{{1,1},{2,0}},.15},{"return_fsi_0d",{{2,1},{0,1}},.10}});
        };
        auto c=make(inexact),replay=make(inexact);
        // New solver path is compared to a full reduced dense reference,
        // not just accepted on the basis of a small preconditioned residual.
        std::unique_ptr<Coupler> dense;
        if(use_schur)dense=std::make_unique<Coupler>(make());
        const auto one_volume=[](const Coupler& x){return dynamic_cast<const Cardio1DAdapter&>(x.model(1)).network().volume();};
        const auto zero_volume=[](const Coupler& x){return dynamic_cast<const Cardio0DAdapter&>(x.model(0)).storage_change_m3();};
        const double initial_1d=one_volume(c);
        double initial_3d=0.,last_3d=0.,total_budget=0.,max_global=0.,activity_1d=0.,activity_3d=0.;
        Options o;o.pressure_scale_pa=1.;o.flow_scale_m3_s=.01;
        o.abs_flow_tol=1e-10;o.rel_flow_tol=1e-8;o.fd_relative_step=1e-5;
        auto dense_options=o;
        if(inexact)dense_options.analytic_jacobian=false;
        if(use_schur){
            o.linear_solver=reduced?LinearSolver::petsc_reduced:LinearSolver::petsc_gmres;
            o.petsc_preconditioner=PetscPreconditioner::interface_schur;
            o.schur_retained_junctions={1,2}; // both native FSI attachments
            o.schur_interior_block_size=1;
            o.inexact_newton=inexact;
        }
        std::size_t linear_iterations=0;
        std::ofstream raw,forcing;
        if(rank==0){
            raw.open(root/"multiscale.csv");
            if(inexact){forcing.open(root/"forcing.csv");forcing<<std::setprecision(17)<<"step,iteration,target,achieved,strict_retries,linear_iterations\n";}
            raw<<std::setprecision(17)<<"step,t0,t1,p_A,p_interface,p_V,zero_A,zero_V,one_A,one_B,fsi_1,fsi_7,"
               <<"zero_before,zero_after,one_before,one_after,fsi_before,fsi_after,"
               <<"fsi_work_1,fsi_work_7,one_work_A,one_work_B,iterations,model_trials\n";
        }
        int k=0;
        for(double h:{.004,.003,.004,.003}){
            if(k==2){std::stringstream cp;c.save_checkpoint(cp);replay.load_checkpoint(cp);}
            const double z0=zero_volume(c),v0=one_volume(c);
            const auto r=c.step(h,o);
            linear_iterations+=r.linear_iterations;
            if(reduced)require(r.reduced_matvecs>0&&r.reduced_pc_applications>0&&r.peak_reduced_pc_entries>0,
                "native three-domain Newton did not exercise ReducedOperator MatShell");
            if(inexact){
                require(!r.forcing_targets.empty()&&r.forcing_targets.size()==r.achieved_linear_relative_residuals.size(),"native forcing receipt");
                for(std::size_t j=0;j<r.forcing_targets.size();++j){
                    require(r.achieved_linear_relative_residuals[j]<=r.forcing_targets[j],"native forcing true residual");
                    if(rank==0)forcing<<k+1<<','<<j+1<<','<<r.forcing_targets[j]<<','<<r.achieved_linear_relative_residuals[j]<<','
                        <<r.inexact_linear_retries<<','<<r.linear_iterations<<'\n';
                }
            }
            if(dense){
                const auto d=dense->step(h,dense_options);
                require(d.pressure_pa.size()==r.pressure_pa.size(),"dense/Schur interface shape");
                for(std::size_t j=0;j<r.pressure_pa.size();++j)
                    require(std::abs(r.pressure_pa[j]-d.pressure_pa[j])<1e-6,"native Schur pressure differs from dense");
                for(std::size_t i=0;i<r.inward_volume_m3.size();++i)
                    for(std::size_t k=0;k<r.inward_volume_m3[i].size();++k)
                        require(std::abs(r.inward_volume_m3[i][k]-d.inward_volume_m3[i][k])<1e-11,"native Schur volume differs from dense");
            }
            const auto& z=dynamic_cast<const Cardio0DAdapter&>(c.model(0));
            const auto& one=dynamic_cast<const Cardio1DAdapter&>(c.model(1));
            const auto& fsi=dynamic_cast<const EonSimFsiAdapter&>(c.model(2));
            const auto& x=fsi.exchanges();
            require(x.size()==2&&x[0].volume_before_m3==x[1].volume_before_m3&&
                    x[0].volume_after_m3==x[1].volume_after_m3,"one native FSI fluid inventory");
            if(k==0){initial_3d=x[0].volume_before_m3;last_3d=initial_3d;}
            require(x[0].volume_before_m3==last_3d&&one.network().time()==c.time_s()&&fsi.time_s()==c.time_s(),
                    "native clock or FSI inventory continuity");
            const Inventory before{z0,v0,x[0].volume_before_m3},after{zero_volume(c),one_volume(c),x[0].volume_after_m3};
            require(z.other_external_inward_m3()==0.,"closed ring has an external source");
            double junction=0.;
            for(double v:r.junction_volume_residual_m3){require(std::abs(v)<1e-10,"junction exchange");junction+=std::abs(v);}
            const double eps=1e-12;
            for(std::size_t i=0;i<3;++i){
                const auto& v=r.inward_volume_m3.at(i);
                require(v.size()==2,"three native two-port domains");
                const double inward=v[0]+v[1];
                const double budget=i==2?5e-7+.03*std::abs(inward):eps;
                require(std::abs(after[i]-before[i]-inward)<budget,"native domain inventory residual");
                total_budget+=budget;
                if(i==1)activity_1d+=std::abs(v[0])+std::abs(v[1]);
                if(i==2)activity_3d+=std::abs(v[0])+std::abs(v[1]);
            }
            total_budget+=junction;
            const double drift=after[0]+(after[1]-initial_1d)+(after[2]-initial_3d);
            require(std::abs(drift)<total_budget,"closed system cumulative inventory budget");
            max_global=std::max(max_global,std::abs(drift));last_3d=after[2];
            require(one.last_inward_pressure_work_j().size()==2,"native 1D work receipt");
            for(std::size_t i=0;i<2;++i){
                require(r.inward_volume_m3[2][i]==-x[i].outward_volume_m3,"native FSI orientation");
                require(std::abs(x[i].outward_pressure_work_j+x[i].pressure_pa*r.inward_volume_m3[2][i])<1e-12,"FSI work sign");
            }
            if(k>=2){
                const auto replayed=replay.step(h,o);
                require(replayed.pressure_pa==r.pressure_pa&&replayed.inward_volume_m3==r.inward_volume_m3&&
                        zero_volume(replay)==after[0]&&one_volume(replay)==after[1],"whole native three-domain restart replay");
                const auto& other=dynamic_cast<const EonSimFsiAdapter&>(replay.model(2)).exchanges();
                require(other[0].volume_after_m3==after[2]&&other[0].outward_pressure_work_j==x[0].outward_pressure_work_j&&
                        other[1].outward_pressure_work_j==x[1].outward_pressure_work_j,"native FSI restart receipt");
            }
            if(rank==0){
                raw<<k+1<<','<<r.start_s<<','<<r.end_s;
                for(double p:r.pressure_pa)raw<<','<<p;
                for(const auto& v:r.inward_volume_m3)for(double y:v)raw<<','<<y;
                for(int i=0;i<3;++i)raw<<','<<before[i]<<','<<after[i];
                for(const auto& e:x)raw<<','<<e.outward_pressure_work_j;
                for(double w:one.last_inward_pressure_work_j())raw<<','<<w;
                raw<<','<<r.newton_iterations<<','<<r.model_trials<<'\n';
            }
            ++k;
        }
        require(activity_1d>1e-9&&activity_3d>1e-9,"nontrivial native transport through both spatial models");
        if(use_schur)require(linear_iterations>0,"native PETSc interface Schur was not exercised");
        if(rank==0){
            if(inexact){forcing.close();require(bool(forcing),"native forcing evidence write");}
            if(use_schur)std::cout<<"native three-domain PETSc Schur vs dense passed, linear_iterations="<<linear_iterations<<'\n';raw.close();require(bool(raw),"raw multiscale evidence write");
            std::cout<<std::setprecision(17)<<"native 0D-1D-3D ring, four windows, ranks="<<size
                <<" max_inventory_drift_m3="<<max_global<<" activity_1d_m3="<<activity_1d
                <<" activity_3d_m3="<<activity_3d<<" cumulative_budget_m3="<<total_budget<<'\n';}
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int result=0;MPI_Allreduce(&status,&result,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return result;
}
