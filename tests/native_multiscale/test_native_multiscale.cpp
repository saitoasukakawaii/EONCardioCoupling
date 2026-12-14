#include <eoncardiocoupling/team_coupler.hpp>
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
// 4 ranks, 3 independent physical teams: 0D on rank 0,
// 1D on rank 1, distributed FSI on ranks 2/3.
void native_teams(MPI_Comm world,const fs::path& file,const fs::path& root){
    int rank=0,size=0;MPI_Comm_rank(world,&rank);MPI_Comm_size(world,&size);
    require(size==4,"native teams test requires four ranks");
    const int color=std::min(rank,2);
    DomainTeam team(world,color);
    auto sync=[&](const auto& action){
        int bad=0,all=0;
        try{action();}catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';bad=1;}
        MPI_Allreduce(&bad,&all,1,MPI_INT,MPI_MAX,world);
        require(!all,"native team qualification stage failed");
    };
    auto cfg=eonsim::read_config(file);
    std::shared_ptr<const eonsim::MeshPartition> mesh;
    sync([&]{if(rank==0)fs::create_directories(root);});
    sync([&]{
        if(color==2&&team.leader()){
            auto full=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(full,2,root/"partition");
        }
    });
    sync([&]{if(color==2)mesh=std::make_shared<const eonsim::MeshPartition>(
        eonsim::read_partition(root/"partition",team.rank(),2));});
    auto zero=[](){return std::make_unique<Cardio0DAdapter>(circulation(),std::vector<std::string>{"A","V"},.001);};
    auto one=[](){return std::make_unique<Cardio1DAdapter>(artery());};
    auto fsi=[&](bool exact,const char* where){
        auto c=cfg;c.fsi.external_exact_port_tangent=exact;
        return std::make_unique<EonSimFsiAdapter>(team.native(),mesh,c,std::vector<int>{1,7},root/where);
    };
    const std::array<std::vector<std::size_t>,3> maps{{{0,2},{0,1},{1,2}}};
    const Vector initial{.30,.15,.10};
    std::unique_ptr<Model> local;
    sync([&]{
        if(color==0)local=zero();else if(color==1)local=one();else local=fsi(true,"team-fsi");
    });
    Vector p;for(auto j:maps[color])p.push_back(initial[j]);
    TeamCoupler c(team,std::move(local),3,maps[color],p);
    std::unique_ptr<TeamCoupler> restarted;
    std::ofstream restart_evidence;
    // Independent dense all-FD reference executes on the FSI team only,
    // using the SAME two-rank mesh partition, not a replicated world solve.
    std::unique_ptr<Coupler> oracle;
    sync([&]{if(color==2){
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(zero());m.push_back(one());m.push_back(fsi(false,"reference-fsi"));
        oracle=std::make_unique<Coupler>(std::move(m),std::vector<Junction>{
            {"arterial_0d_1d",{{0,0},{1,0}},.30},
            {"arterial_1d_fsi",{{1,1},{2,0}},.15},{"return_fsi_0d",{{2,1},{0,1}},.10}});
    }});
    TeamNewtonOptions o;o.abs_flow_tol=1e-10;o.rel_flow_tol=1e-8;
    o.schur_retained_junctions={1,2};
    o.pressure_scale_pa=1.;o.flow_scale_m3_s=.01;o.fd_relative_step=1e-5;
    Options ref;ref.abs_flow_tol=o.abs_flow_tol;ref.rel_flow_tol=o.rel_flow_tol;
    ref.pressure_scale_pa=o.pressure_scale_pa;ref.flow_scale_m3_s=o.flow_scale_m3_s;
    ref.fd_relative_step=o.fd_relative_step;ref.analytic_jacobian=false;
    std::ofstream raw;
    sync([&]{if(rank==0){raw.open(root/"teams.csv");require(bool(raw),"native teams evidence open");
        raw<<std::setprecision(17)<<"step,t0,t1,p_A,p_interface,p_V,zero_A,zero_V,one_A,one_B,fsi_1,fsi_7,"
            <<"reference_p_A,reference_p_interface,reference_p_V,reference_zero_A,reference_zero_V,reference_one_A,reference_one_B,"
            <<"reference_fsi_1,reference_fsi_7,max_flow_residual,newton_iterations,linear_iterations,matvecs\n";
    }});
    int step=0;
    for(double h:{.004,.003,.004,.003}){
        if(step==2){
            const auto generation=root/"team-restart-generation";
            c.save_checkpoint(generation);
            std::unique_ptr<Model> fresh;
            sync([&]{if(color==0)fresh=zero();else if(color==1)fresh=one();else fresh=fsi(true,"team-fsi");});
            restarted=std::make_unique<TeamCoupler>(team,std::move(fresh),3,maps[color],p);
            restarted->load_checkpoint(generation);
            sync([&]{
                require(restarted->time_s()==c.time_s()&&restarted->local_pressure_pa()==c.local_pressure_pa()&&
                        restarted->model().checkpoint()==c.model().checkpoint(),"native team checkpoint descriptor parity");
                if(rank==0){restart_evidence.open(root/"teams_restart.csv");require(bool(restart_evidence),"restart evidence open");
                    restart_evidence<<std::setprecision(17)<<"step,time_s,max_pressure_error_pa,max_volume_error_m3\n";}
            });
        }
        const auto result=c.step(h,o);Vector expected(9);
        if(restarted){
            const auto replay=restarted->step(h,o);
            double local_errors[2]{},global_errors[2]{};
            sync([&]{
                require(replay.start_s==result.start_s&&replay.end_s==result.end_s,"native team restart clock");
                for(std::size_t j=0;j<2;++j){
                    local_errors[0]=std::max(local_errors[0],std::abs(replay.local_pressure_pa[j]-result.local_pressure_pa[j]));
                    local_errors[1]=std::max(local_errors[1],std::abs(replay.local_inward_volume_m3[j]-result.local_inward_volume_m3[j]));
                }
                restarted->model().validate_checkpoint_time(restarted->time_s());
            });
            MPI_Allreduce(local_errors,global_errors,2,MPI_DOUBLE,MPI_MAX,world);
            sync([&]{
                require(global_errors[0]<=1e-9&&global_errors[1]<=1e-14,"native team restart continuation mismatch");
                if(rank==0)restart_evidence<<step+1<<','<<result.end_s<<','<<global_errors[0]<<','<<global_errors[1]<<'\n';
            });
        }
        sync([&]{if(color==2){
            const auto r=oracle->step(h,ref);
            for(std::size_t j=0;j<3;++j)expected[j]=r.pressure_pa[j];
            for(std::size_t i=0;i<3;++i)for(std::size_t j=0;j<2;++j)expected[3+2*i+j]=r.inward_volume_m3[i][j];
        }});
        MPI_Bcast(expected.data(),9,MPI_DOUBLE,2,world);
        sync([&]{
            require(result.matvecs>0&&result.linear_iterations>0&&result.schur_pc_applications>0,
                "distributed native team shell/Schur PC not exercised");
            for(std::size_t j=0;j<2;++j){
                require(std::abs(result.local_pressure_pa[j]-expected[maps[color][j]])<1e-6,"native team pressure vs dense");
                require(std::abs(result.local_inward_volume_m3[j]-expected[3+2*color+j])<1e-11,"native team exchange vs dense");
            }
            c.model().validate_checkpoint_time(c.time_s());
        });
        // Assemble the small independent fixture evidence on rank zero;
        // this gather is a test only and is not used in TeamCoupler.
        Vector local_values(9),global(9);
        if(team.leader()){
            // Each junction appears twice: one designated owner for pressure.
            if(color==0){local_values[0]=result.local_pressure_pa[0];local_values[2]=result.local_pressure_pa[1];}
            if(color==1)local_values[1]=result.local_pressure_pa[1];
            for(std::size_t j=0;j<2;++j)local_values[3+2*color+j]=result.local_inward_volume_m3[j];
        }
        MPI_Reduce(local_values.data(),global.data(),9,MPI_DOUBLE,MPI_SUM,0,world);
        ++step;
        if(rank==0){
            raw<<step<<','<<result.start_s<<','<<result.end_s;
            for(double v:global)raw<<','<<v;
            for(double v:expected)raw<<','<<v;
            raw<<','<<result.max_junction_flow_residual<<','<<result.newton_iterations<<','
                <<result.linear_iterations<<','<<result.matvecs<<'\n';
        }
    }
    sync([&]{if(rank==0){raw.close();restart_evidence.close();require(bool(raw)&&bool(restart_evidence),"native teams evidence write");}});
    const auto accepted=c.time_s();const auto before=c.local_pressure_pa();
    auto invalid=o;invalid.max_iterations=rank==0?24:25;
    bool rejected=false;try{c.step(.004,invalid);}catch(const std::invalid_argument&){rejected=true;}
    sync([&]{require(rejected&&c.time_s()==accepted&&c.local_pressure_pa()==before,"native team configuration rollback");});
    if(rank==0)std::cout<<"Actual 0D/1D/two-rank FSI domain teams: dense reference and distributed Newton passed\n";
}
int main(int argc,char** argv){
    if(argc!=3&&argc!=4)return 2;
    const bool reduced=argc==4&&std::string(argv[3])=="petsc-reduced-inexact";
    const bool inexact=reduced||(argc==4&&std::string(argv[3])=="petsc-schur-inexact");
    const bool use_schur=inexact||(argc==4&&std::string(argv[3])=="petsc-schur");
    const bool teams=argc==4&&std::string(argv[3])=="native-teams";
    if(argc==4&&!use_schur&&!teams)return 2;
    const auto file=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        if(teams)native_teams(comm,file,root);
        else {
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
        }
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int result=0;MPI_Allreduce(&status,&result,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return result;
}
