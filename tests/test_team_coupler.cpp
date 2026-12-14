#include <eoncardiocoupling/team_coupler.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <petscsys.h>
#include <iostream>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <limits>
#include <locale>
using namespace eon::cardio::coupling;
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
class CollectiveResistor final:public Model {
    MPI_Comm comm_;double reference_,time_=0.;bool fail_=false;
public:
    CollectiveResistor(MPI_Comm c,double p,bool fail=false):comm_(c),reference_(p),fail_(fail){}
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<CollectiveResistor>(*this);}
    Vector advance(double t,double h,const Vector& p)override{
        double lo=0.,hi=0.;MPI_Allreduce(p.data(),&lo,1,MPI_DOUBLE,MPI_MIN,comm_);
        MPI_Allreduce(p.data(),&hi,1,MPI_DOUBLE,MPI_MAX,comm_);
        if(lo!=hi||t!=time_)throw TrialFailure("Collective model command disagreement");
        if(fail_)throw TrialFailure("Injected collective team failure");
        time_+=h;return {h*(p[0]-reference_)/1e8};
    }
    Matrix volume_jacobian(double,double h,const PressureWaveform&)const override{return {{h/1e8}};}
    std::string checkpoint()const override{
        std::ostringstream out;out.imbue(std::locale::classic());
        out<<std::setprecision(std::numeric_limits<double>::max_digits10)<<reference_<<' '<<time_<<' '<<fail_;
        return out.str();
    }
    void restore_checkpoint(const std::string& payload)override{
        std::istringstream in(payload);in.imbue(std::locale::classic());double p=0.,t=0.;bool fail=false;
        if(!(in>>p>>t>>fail)||p!=reference_||fail!=fail_||!std::isfinite(t)||t<0.)
            throw std::invalid_argument("Wrong collective resistor checkpoint");
        in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing collective resistor checkpoint");time_=t;
    }
    void validate_checkpoint_time(double t)const override{if(t!=time_)throw std::invalid_argument("Wrong collective resistor clock");}
};
int main(int argc,char** argv){
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    int rank=0,size=0,bad=0;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&size);
    try{
        require(size==2||size==4,"team test needs two or four ranks");
        const int color=rank/(size/2);DomainTeam team(PETSC_COMM_WORLD,color);
        TeamCoupler c(team,std::make_unique<CollectiveResistor>(team.native(),color?6000.:10000.),1,{0},{7500.});
        TeamNewtonOptions o;o.abs_flow_tol=1e-14;o.rel_flow_tol=1e-10;
        for(bool analytic:{true,false}){
            o.analytic_jacobian=analytic;
            TeamCoupler trial(team,std::make_unique<CollectiveResistor>(team.native(),color?6000.:10000.),1,{0},{7500.});
            auto s=trial.step(.01,o);
            require(s.newton_iterations>0&&s.matvecs>0&&s.model_trials>=(analytic?2u:3u),
                "collective analytic/FD path not exercised");
            require(std::abs(s.local_pressure_pa[0]-8000.)<1e-5,"team Newton pressure");
            require(std::abs(s.local_inward_volume_m3[0]-(color?1.:-1.)*2e-7)<1e-14,"team Newton volume sign");
        }
        namespace fs=std::filesystem;
        const auto generation=fs::absolute("team-checkpoint-"+std::to_string(size));
        if(rank==0)fs::remove_all(generation);MPI_Barrier(PETSC_COMM_WORLD);
        c.step(.01,o);c.save_checkpoint(generation);
        const auto saved_time=c.time_s();const auto saved_model=c.model().checkpoint();
        TeamCoupler resumed(team,std::make_unique<CollectiveResistor>(team.native(),color?6000.:10000.),1,{0},{7500.});
        resumed.load_checkpoint(generation);
        require(resumed.time_s()==saved_time&&resumed.local_pressure_pa()==c.local_pressure_pa()&&
                resumed.model().checkpoint()==saved_model,"same-team checkpoint restore");
        const auto direct=c.step(.007,o),replayed=resumed.step(.007,o);
        require(direct.local_pressure_pa==replayed.local_pressure_pa&&direct.local_inward_volume_m3==replayed.local_inward_volume_m3,
                "same-team checkpoint continuation");
        const auto before_model=resumed.model().checkpoint();const auto before_p=resumed.local_pressure_pa();
        const auto before_time=resumed.time_s();
        bool refused_save=false;try{c.save_checkpoint(generation);}catch(const std::invalid_argument&){refused_save=true;}
        require(refused_save,"existing generation must not be overwritten");
        // Corrupt only one rank's descriptor. The collective restore
        // must refuse before entering any native backend restore.
        if(rank==size-1){
            std::ofstream out(generation/("rank-"+std::to_string(rank)+".checkpoint"),std::ios::binary|std::ios::app);
            out<<"corrupt";out.close();
        }
        MPI_Barrier(PETSC_COMM_WORLD);
        bool bad_restore=false;try{resumed.load_checkpoint(generation);}catch(const std::invalid_argument&){bad_restore=true;}
        require(bad_restore&&resumed.time_s()==before_time&&resumed.local_pressure_pa()==before_p&&
                resumed.model().checkpoint()==before_model,"corrupted rank checkpoint must roll back globally");
        if(rank==0)fs::remove(generation/"COMPLETE");MPI_Barrier(PETSC_COMM_WORLD);
        bad_restore=false;try{resumed.load_checkpoint(generation);}catch(const std::exception&){bad_restore=true;}
        require(bad_restore&&resumed.model().checkpoint()==before_model,"partial generation must fail closed");
        MPI_Barrier(PETSC_COMM_WORLD);if(rank==0)fs::remove_all(generation);MPI_Barrier(PETSC_COMM_WORLD);
        auto invalid=o;invalid.max_iterations=rank==0?24:25;const auto t=c.time_s();
        bool refused=false;try{c.step(.01,invalid);}catch(const std::invalid_argument&){refused=true;}
        require(refused&&c.time_s()==t,"rank-disagreeing team options");
        TeamCoupler broken(team,std::make_unique<CollectiveResistor>(team.native(),8000.,color==1),1,{0},{7500.});
        refused=false;try{broken.step(.01,o);}catch(const TrialFailure&){refused=true;}
        require(refused&&broken.time_s()==0.&&broken.local_pressure_pa()[0]==7500.,"cross-team trial rollback");
        refused=false;try{TeamCoupler wrong(team,std::make_unique<CollectiveResistor>(team.native(),8000.),1,{0},{7500.+color});}
        catch(const std::invalid_argument&){refused=true;}
        require(refused,"inconsistent initial team pressures");
        if(rank==0)std::cout<<"Collective team Newton, pressure agreement, FD, checkpoint and rollback passed on "<<size<<" ranks\n";
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';bad=1;}
    int all=0;MPI_Allreduce(&bad,&all,1,MPI_INT,MPI_MAX,PETSC_COMM_WORLD);PetscFinalize();return all;
}
