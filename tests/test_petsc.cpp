#include <eoncardiocoupling/reference_models.hpp>
#include <petscsys.h>
#include <cmath>
#include <iostream>
using namespace eon::cardio::coupling;
Coupler network(){
    std::vector<std::unique_ptr<Model>> m;std::vector<Junction> j(32);
    for(std::size_t i=0;i<j.size();++i){
        j[i].name="node"+std::to_string(i);j[i].initial_pressure_pa=8000;
        m.push_back(std::make_unique<Resistor>(1e8,6000+100*i));j[i].ports.push_back({i,0});
    }
    for(std::size_t i=1;i<j.size();++i){
        const auto k=m.size();m.push_back(std::make_unique<Chamber>(2e7,2e7,1e8,1e8,1.,80e-6));
        j[i-1].ports.push_back({k,0});j[i].ports.push_back({k,1});
    }
    return Coupler(std::move(m),std::move(j));
}
int main(int argc,char** argv){
    Options p;p.linear_solver=LinearSolver::petsc_gmres;
    // The library does not implicitly initialize or finalize PETSc.
    bool rejected=false;try{auto c=network();c.step(.01,p);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected)return 1;
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int status=0;
    try{
        auto dense=network(),jac=network(),ilu=network(),schur=network();
        Options d;d.abs_flow_tol=1e-14;d.rel_flow_tol=1e-10;
        p=d;p.linear_solver=LinearSolver::petsc_gmres;auto q=p;q.petsc_preconditioner=PetscPreconditioner::ilu;
        auto s=p;s.petsc_preconditioner=PetscPreconditioner::interface_schur;s.schur_interior_block_size=1;
        for(std::size_t j=1;j<32;j+=2)s.schur_retained_junctions.push_back(j);
        for(int k=0;k<3;++k){
            auto a=dense.step(.01,d),b=jac.step(.01,p),c=ilu.step(.01,q),e=schur.step(.01,s);
            for(std::size_t i=0;i<a.pressure_pa.size();++i)
                if(std::abs(a.pressure_pa[i]-b.pressure_pa[i])>1e-5||std::abs(a.pressure_pa[i]-c.pressure_pa[i])>1e-5||std::abs(a.pressure_pa[i]-e.pressure_pa[i])>1e-5)
                    throw std::runtime_error("PETSc interface differs from dense reference");
            if(!b.linear_iterations||!c.linear_iterations||!e.linear_iterations||e.linear_iterations>=b.linear_iterations)throw std::runtime_error("PETSc GMRES not exercised");
            std::cout<<"PETSc 32 ports: Jacobi "<<b.linear_iterations<<", ILU "<<c.linear_iterations<<", Schur "<<e.linear_iterations<<" iterations\n";
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';status=1;}
    if(PetscFinalize())return 1;
    return status;
}
