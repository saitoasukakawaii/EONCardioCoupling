#pragma once
#include "sparse.hpp"
#include <petscksp.h>
#include <type_traits>
#include <string>
namespace eon::cardio::coupling::detail {
static_assert(std::is_same_v<PetscScalar,double>,"Coupling PETSc requires a real double build");
inline void petsc_check(PetscErrorCode code,const char* call){
    if(code)throw TrialFailure(std::string(call)+" failed, PETSc error "+std::to_string(code));
}
inline void require_petsc(){
    PetscBool initialized=PETSC_FALSE,finalized=PETSC_FALSE;
    petsc_check(PetscInitialized(&initialized),"PetscInitialized");
    petsc_check(PetscFinalized(&finalized),"PetscFinalized");
    if(!initialized||finalized)throw std::invalid_argument("Caller must initialize PETSc before coupling");
}
inline PetscInt petsc_index(std::size_t n){
    if(n>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()))
        throw std::invalid_argument("PETSc index overflow");
    return static_cast<PetscInt>(n);
}
struct PetscSolveObjects {
    Mat A=nullptr;Vec b=nullptr,x=nullptr;KSP ksp=nullptr;
    ~PetscSolveObjects(){if(ksp)KSPDestroy(&ksp);if(x)VecDestroy(&x);if(b)VecDestroy(&b);if(A)MatDestroy(&A);}
    PetscSolveObjects()=default;
    PetscSolveObjects(const PetscSolveObjects&)=delete;
    PetscSolveObjects& operator=(const PetscSolveObjects&)=delete;
};
// The interface is currently replicated and assembled on the owner thread.
// PETSC_COMM_SELF is intentional: this is not a distributed Jacobian claim.
inline Vector petsc_gmres(const Sparse& A,const Vector& rhs,const Options& o,std::size_t& iterations){
    require_petsc();
    const auto n=petsc_index(rhs.size());
    if(n<=0||A.size()!=rhs.size())throw std::invalid_argument("Invalid PETSc interface matrix");
    PetscSolveObjects z;
    std::vector<PetscInt> nnz(rhs.size());
    for(std::size_t i=0;i<A.size();++i){
        if(A[i].empty()||!std::isfinite(rhs[i]))throw TrialFailure("Invalid PETSc interface row");
        nnz[i]=petsc_index(A[i].size());
    }
    petsc_check(MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,0,nnz.data(),&z.A),"MatCreateSeqAIJ");
    for(std::size_t i=0;i<A.size();++i){
        std::vector<PetscInt> cols;Vector vals;
        for(auto [j,v]:A[i]){
            if(j>=rhs.size()||!std::isfinite(v))throw TrialFailure("Invalid PETSc matrix entry");
            cols.push_back(petsc_index(j));vals.push_back(v);
        }
        const auto row=petsc_index(i);
        petsc_check(MatSetValues(z.A,1,&row,nnz[i],cols.data(),vals.data(),INSERT_VALUES),"MatSetValues");
    }
    petsc_check(MatAssemblyBegin(z.A,MAT_FINAL_ASSEMBLY),"MatAssemblyBegin");
    petsc_check(MatAssemblyEnd(z.A,MAT_FINAL_ASSEMBLY),"MatAssemblyEnd");
    petsc_check(VecCreateSeq(PETSC_COMM_SELF,n,&z.b),"VecCreateSeq");
    petsc_check(VecDuplicate(z.b,&z.x),"VecDuplicate");
    std::vector<PetscInt> rows(rhs.size());std::iota(rows.begin(),rows.end(),PetscInt{0});
    petsc_check(VecSetValues(z.b,n,rows.data(),rhs.data(),INSERT_VALUES),"VecSetValues");
    petsc_check(VecAssemblyBegin(z.b),"VecAssemblyBegin");petsc_check(VecAssemblyEnd(z.b),"VecAssemblyEnd");
    petsc_check(KSPCreate(PETSC_COMM_SELF,&z.ksp),"KSPCreate");
    petsc_check(KSPSetOperators(z.ksp,z.A,z.A),"KSPSetOperators");
    petsc_check(KSPSetType(z.ksp,KSPGMRES),"KSPSetType");
    petsc_check(KSPGMRESSetRestart(z.ksp,petsc_index(std::min(rhs.size(),o.gmres_restart))),"KSPGMRESSetRestart");
    PC pc=nullptr;petsc_check(KSPGetPC(z.ksp,&pc),"KSPGetPC");
    petsc_check(PCSetType(pc,o.petsc_preconditioner==PetscPreconditioner::ilu?PCILU:PCJACOBI),"PCSetType");
    petsc_check(KSPSetPCSide(z.ksp,PC_RIGHT),"KSPSetPCSide");
    petsc_check(KSPSetNormType(z.ksp,KSP_NORM_UNPRECONDITIONED),"KSPSetNormType");
    petsc_check(KSPSetTolerances(z.ksp,o.gmres_relative_tol,PETSC_DEFAULT,PETSC_DEFAULT,petsc_index(o.gmres_max_iterations)),"KSPSetTolerances");
    petsc_check(KSPSolve(z.ksp,z.b,z.x),"KSPSolve");
    KSPConvergedReason reason;PetscInt used=0;
    petsc_check(KSPGetConvergedReason(z.ksp,&reason),"KSPGetConvergedReason");
    petsc_check(KSPGetIterationNumber(z.ksp,&used),"KSPGetIterationNumber");
    if(reason<=0||used<0)throw TrialFailure("PETSc interface GMRES diverged, reason "+std::to_string(static_cast<int>(reason)));
    iterations+=static_cast<std::size_t>(used);
    Vector x(rhs.size());const PetscScalar* read=nullptr;
    petsc_check(VecGetArrayRead(z.x,&read),"VecGetArrayRead");
    std::copy_n(read,x.size(),x.begin());
    petsc_check(VecRestoreArrayRead(z.x,&read),"VecRestoreArrayRead");
    Vector raw(rhs.size());
    for(std::size_t i=0;i<x.size();++i){
        if(!std::isfinite(x[i]))throw TrialFailure("Nonfinite PETSc correction");
        raw[i]=-rhs[i];for(auto [j,v]:A[i])raw[i]+=v*x[j];
        if(!std::isfinite(raw[i]))throw TrialFailure("Nonfinite PETSc true residual");
    }
    const double residual=norm2(raw),scale=norm2(rhs);
    if(!std::isfinite(residual)||!std::isfinite(scale)||residual>std::max(10*o.gmres_relative_tol*scale,1e-15))
        throw TrialFailure("PETSc true residual above tolerance");
    return x;
}
}
