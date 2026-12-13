#include <eoncardiocoupling/team_coupler.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <petscsys.h>
#include <iostream>
#include <cmath>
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
        auto invalid=o;invalid.max_iterations=rank==0?24:25;const auto t=c.time_s();
        bool refused=false;try{c.step(.01,invalid);}catch(const std::invalid_argument&){refused=true;}
        require(refused&&c.time_s()==t,"rank-disagreeing team options");
        TeamCoupler broken(team,std::make_unique<CollectiveResistor>(team.native(),8000.,color==1),1,{0},{7500.});
        refused=false;try{broken.step(.01,o);}catch(const TrialFailure&){refused=true;}
        require(refused&&broken.time_s()==0.&&broken.local_pressure_pa()[0]==7500.,"cross-team trial rollback");
        refused=false;try{TeamCoupler wrong(team,std::make_unique<CollectiveResistor>(team.native(),8000.),1,{0},{7500.+color});}
        catch(const std::invalid_argument&){refused=true;}
        require(refused,"inconsistent initial team pressures");
        if(rank==0)std::cout<<"Collective team Newton, pressure agreement, FD and rollback passed on "<<size<<" ranks\n";
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';bad=1;}
    int all=0;MPI_Allreduce(&bad,&all,1,MPI_INT,MPI_MAX,PETSC_COMM_WORLD);PetscFinalize();return all;
}
