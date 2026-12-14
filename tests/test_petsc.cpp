#include <eoncardiocoupling/reference_models.hpp>
#include <eoncardiocoupling/reduced_petsc.hpp>
#include <eoncardiocoupling/full_field.hpp>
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

void reduced_tests(){
    using namespace eon::cardio::coupling::linearization;
    if(!reduced_petsc_available())throw std::runtime_error("PETSc reduced support missing");
    constexpr std::size_t n=32;
    std::vector<DomainBlock> blocks;
    std::vector<DomainActions> actions;
    std::vector<std::vector<std::size_t>> map;
    ReducedPetscOptions opts;
    opts.approximate.resize(n);
    // Independent ring stencil: local Schur = [[2.7,-.1],[-.6,1.9]].
    for(std::size_t i=0;i<n;++i){
        const auto j=(i+1)%n;
        DomainBlock b{{.1+double(i%7)*.03},{.2,-.3},{{2.}},
            {{1.,-1.}},{{.6},{-.2}},{{3.,-.4},{-.7,2.}}};
        blocks.push_back(b);actions.push_back(make_dense_actions(b));map.push_back({i,j});
        opts.approximate[i][i]+=2.7;opts.approximate[i][j]-=.1;
        opts.approximate[j][i]-=.6;opts.approximate[j][j]+=1.9;
        if(i%2)opts.schur_retained_junctions.push_back(i);
    }
    ReducedOperator op(actions,map,n);
    const auto reference=solve_condensed(blocks,map,n);
    auto check=[&](const ReducedPetscResult& r){
        if(!r.iterations||!r.matvecs||r.true_reduced_residual_m3>1e-9)
            throw std::runtime_error("Missing reduced PETSc convergence receipt");
        for(std::size_t i=0;i<n;++i){
            if(std::abs(r.correction.pressure_pa[i]-reference.pressure_pa[i])>1e-9||
               std::abs(r.correction.state[i][0]-reference.state[i][0])>1e-9||
               std::abs(r.full_residual.internal[i][0])>1e-12||
               std::abs(r.full_residual.junction[i])>1e-9)
                throw std::runtime_error("MatShell correction differs from dense block reference");
        }
    };
    const auto plain=solve_reduced_petsc(op);check(plain);
    if(plain.pc_applications)throw std::runtime_error("PCNONE unexpectedly applied a shell");
    auto jac=opts;jac.preconditioner=ReducedPC::jacobi;jac.schur_retained_junctions.clear();
    check(solve_reduced_petsc(op,jac));
    opts.preconditioner=ReducedPC::interface_schur;opts.schur_interior_block_size=1;
    const auto schur=solve_reduced_petsc(op,opts);check(schur);
    if(schur.iterations!=1||schur.iterations>=plain.iterations||
       !schur.pc_applications||schur.schur_blocks!=n/2||schur.schur_dropped_entries!=0)
        throw std::runtime_error("Exact ring Schur preconditioner not exercised");
    // Intentionally use a different approximate matrix from the exact shell.
    // Omit one cross-port contribution; the physical solution must not change.
    auto approximate=opts;approximate.approximate[0].erase(1);
    check(solve_reduced_petsc(op,approximate));
    ReducedPetscOptions flexible;flexible.method=ReducedKrylov::fgmres;
    flexible.preconditioner=ReducedPC::custom;
    std::size_t applications=0;
    flexible.custom_inverse=[&](const Vector& x){
        Vector y=x;const double scale=(++applications%2?1.:.5)/4.6;
        for(auto& v:y)v*=scale;return y;
    };
    const auto fg=solve_reduced_petsc(op,flexible);check(fg);
    if(applications<2||fg.pc_applications!=applications)
        throw std::runtime_error("Variable PC was not exercised");
    bool rejected=false;
    auto invalid=flexible;invalid.method=ReducedKrylov::gmres;
    try{solve_reduced_petsc(op,invalid);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected)throw std::runtime_error("Variable PC accepted by ordinary GMRES");
    rejected=false;invalid=jac;invalid.approximate[0].erase(0);
    try{solve_reduced_petsc(op,invalid);}catch(const TrialFailure&){rejected=true;}
    if(!rejected)throw std::runtime_error("Missing Jacobi diagonal accepted");
    // A failure inside the C callback must return to C++ without unwinding
    // through PETSc. The test owns the temporary error-handler override.
    auto throwing=flexible;
    throwing.custom_inverse=[](const Vector&)->Vector{throw TrialFailure("injected PC callback failure");};
    if(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr))throw std::runtime_error("Push error handler failed");
    rejected=false;
    try{solve_reduced_petsc(op,throwing);}
    catch(const TrialFailure& e){rejected=std::string(e.what())=="injected PC callback failure";}
    catch(...){PetscPopErrorHandler();throw;}
    if(PetscPopErrorHandler()||!rejected)throw std::runtime_error("PC callback failure not preserved");
    DomainBlock zero{{},{0.,0.},{},{},{{},{}},{{1.,0.},{0.,1.}}};
    ReducedOperator z({make_dense_actions(zero)},{{0,0}},1);
    const auto zr=solve_reduced_petsc(z);
    if(zr.correction.pressure_pa[0]!=0.||zr.true_reduced_residual_m3!=0.)
        throw std::runtime_error("Zero reduced RHS failed");
    std::cout<<"MatShell ring: GMRES "<<plain.iterations<<", exact Schur "<<schur.iterations
             <<", flexible "<<fg.iterations<<" iterations; callback and residual checks passed\n";
}

void full_field_petsc_tests(){
    namespace li=eon::cardio::coupling::linearization;
    li::DomainBlock a{{.4,-.2},{.1,-.3},{{2.,.3},{-.5,3.}},{{1.,.2},{.1,-1.}},
        {{.5,.1},{-.2,.4}},{{3.,-.1},{-.2,2.}}};
    li::DomainBlock b{{.3},{.2,-.1},{{1.7}},{{.4,-.2}},{{.3},{-.1}},{{2.,.2},{.1,1.5}}};
    auto aa=li::make_dense_actions(a),bb=li::make_dense_actions(b);
    // Intentionally inexact inverse for the block PC, so it cannot
    // silently replace the exact full MatShell solve.
    aa.solve_A=[](const Vector& x){return Vector{x[0]/2.,x[1]/3.};};
    li::FullFieldOperator op({aa,bb},{{0,1},{1,0}},2,
        {{{0.,0.},{2.,.5},{.8,2.}},{{0.},{3.},{.7}}},4.,.2);
    const auto ref=li::solve_full_field(op);
    for(bool block:{false,true}){
        li::FullFieldLinearOptions o;o.method=li::FullFieldLinearSolver::petsc_fgmres;o.block_pc=block;
        const auto r=li::solve_full_field(op,o);
        if(!r.iterations||!r.matvecs||(block&&!r.pc_applications))
            throw std::runtime_error("Full-field FGMRES/PC not exercised");
        for(std::size_t i=0;i<r.direction.size();++i)
            if(std::abs(r.direction[i]-ref.direction[i])>1e-9)
                throw std::runtime_error("Full-field FGMRES differs from assembled oracle");
    }
    std::cout<<"Full-field PETSc exact MatShell and approximate block Schur PC passed\n";
}
void production_reduced_tests(){
    auto dense=network(),shell=network(),schur=network(),inexact=network(),fd=network();
    Options d;d.abs_flow_tol=1e-14;d.rel_flow_tol=1e-10;
    auto o=d;o.linear_solver=LinearSolver::petsc_reduced;
    auto p=o;p.petsc_preconditioner=PetscPreconditioner::interface_schur;
    p.schur_interior_block_size=1;
    for(std::size_t j=1;j<32;j+=2)p.schur_retained_junctions.push_back(j);
    auto loose=o;loose.inexact_newton=true;
    auto f=o;f.analytic_jacobian=false;
    for(double h:{.01,.007,.013}){
        const auto ref=dense.step(h,d);
        for(auto* model:{&shell,&schur,&inexact,&fd}){
            const auto& opt=model==&shell?o:model==&schur?p:model==&inexact?loose:f;
            const auto actual=model->step(h,opt);
            if(!actual.reduced_matvecs||!actual.reduced_pc_applications||
               actual.peak_reduced_pc_entries<(std::size_t)32)
                throw std::runtime_error("Production MatShell not exercised");
            if(model!=&schur&&actual.peak_reduced_pc_entries!=32)
                throw std::runtime_error("Production Jacobi assembled global off-diagonals");
            for(std::size_t j=0;j<32;++j)
                if(std::abs(ref.pressure_pa[j]-actual.pressure_pa[j])>1e-4)
                    throw std::runtime_error("Production MatShell pressure differs from dense");
            for(std::size_t j=0;j<ref.inward_volume_m3.size();++j)
                for(std::size_t k=0;k<ref.inward_volume_m3[j].size();++k)
                    if(std::abs(ref.inward_volume_m3[j][k]-actual.inward_volume_m3[j][k])>1e-13)
                        throw std::runtime_error("Production MatShell exchange differs from dense");
            if(model==&inexact){
                if(actual.forcing_targets.empty()||actual.forcing_targets.size()!=actual.achieved_linear_relative_residuals.size())
                    throw std::runtime_error("Production MatShell forcing receipt missing");
                for(std::size_t i=0;i<actual.forcing_targets.size();++i)
                    if(actual.achieved_linear_relative_residuals[i]>actual.forcing_targets[i])
                        throw std::runtime_error("Production MatShell true residual exceeds forcing");
            }
        }
    }
    auto bad=o;bad.petsc_preconditioner=PetscPreconditioner::ilu;
    const auto time=shell.time_s();bool rejected=false;
    try{shell.step(.01,bad);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected||shell.time_s()!=time)throw std::runtime_error("Invalid MatShell ILU accepted");
    // Repeated local ports mapped to the same junction require the
    // off-diagonal local responses in the global Jacobi diagonal.
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Chamber>(2e7,3e7,1e8,1e8,1.,80e-6));
    m.push_back(std::make_unique<Resistor>(1e8,6000));
    Coupler repeated(std::move(m),{{"one",{{0,0},{0,1},{1,0}},8000}});
    auto oracle=repeated.clone();
    const auto a=oracle.step(.01,d),b=repeated.step(.01,o);
    if(std::abs(a.pressure_pa[0]-b.pressure_pa[0])>1e-5||b.peak_reduced_pc_entries!=1)
        throw std::runtime_error("Repeated-port MatShell mismatch");
    std::cout<<"Production Newton MatShell: Jacobi, Schur, FD fallback, repeated ports and forcing passed\n";
}

int main(int argc,char** argv){
    Options p;p.linear_solver=LinearSolver::petsc_gmres;
    // The library does not implicitly initialize or finalize PETSc.
    bool rejected=false;try{auto c=network();c.step(.01,p);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected)return 1;
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int status=0;
    try{
        reduced_tests();production_reduced_tests();full_field_petsc_tests();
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
