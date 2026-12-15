#pragma once
#include <eoncardiocoupling/csr_field.hpp>
#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <chrono>
#include "petsc_solver.hpp"
#include <eoncardiocoupling/fsi_field_partition.hpp>
#include <eonsim/schur_solver.hpp>
#include <optional>

namespace eon::cardio::coupling::detail {
// Owner-thread-only, immutable bounded native CSR with a lazily initialized
// PETSc sparse direct or native nested FieldSplit iterative inverse.
// Retire all receipts before Finalize.
class FsiSparseInverse {
    std::shared_ptr<const linearization::CsrFieldMatrix> matrix_;
    std::size_t n_;
    std::optional<linearization::FsiFieldPartition> fields_;
    std::once_flag once_;
    std::unique_ptr<PetscSolveObjects> factor_;
    NativeFsiSparseInverseStats stats_;
    using Clock=std::chrono::steady_clock;
    static double elapsed(Clock::time_point start){
        return std::chrono::duration<double>(Clock::now()-start).count();
    }

    void setup(){
        const auto start=Clock::now();
        auto next=std::make_unique<PetscSolveObjects>();
        const auto n=petsc_index(n_);
        const auto& a=*matrix_;
        std::vector<PetscInt> row_nnz(n_),columns(a.column_indices.size());
        for(std::size_t i=0;i<n_;++i)
            row_nnz[i]=petsc_index(a.row_offsets[i+1]-a.row_offsets[i]);
        for(std::size_t k=0;k<columns.size();++k)columns[k]=petsc_index(a.column_indices[k]);
        petsc_check(MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,0,row_nnz.data(),&next->A),
                    "FSI sparse MatCreateSeqAIJ");
        petsc_check(MatSetOption(next->A,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE),
                    "FSI sparse MatSetOption");
        for(std::size_t i=0;i<n_;++i){
            if(!row_nnz[i])continue;
            const auto row=petsc_index(i);
            const auto begin=a.row_offsets[i];
            petsc_check(MatSetValues(next->A,1,&row,row_nnz[i],columns.data()+begin,
                                    a.values.data()+begin,INSERT_VALUES),"FSI sparse MatSetValues");
        }
        petsc_check(MatAssemblyBegin(next->A,MAT_FINAL_ASSEMBLY),"FSI sparse MatAssemblyBegin");
        petsc_check(MatAssemblyEnd(next->A,MAT_FINAL_ASSEMBLY),"FSI sparse MatAssemblyEnd");
        petsc_check(MatCreateVecs(next->A,&next->x,&next->b),"FSI sparse MatCreateVecs");
        petsc_check(KSPCreate(PETSC_COMM_SELF,&next->ksp),"FSI sparse KSPCreate");
        petsc_check(KSPSetOperators(next->ksp,next->A,next->A),"FSI sparse KSPSetOperators");
        if(fields_){
            eonsim::AlgebraLayout layout;
            layout.owned=layout.global=n;layout.begin=0;
            for(std::size_t k=0;k<fields_->size();++k){
                auto& indices=layout.fields[linearization::fsi_field_names[k]];
                for(auto row:(*fields_)[k])indices.push_back(petsc_index(row));
            }
            // The existing native FSI configuration owns the nested
            // flow(u/p Schur)/mesh/structure topology and child GAMG setup.
            petsc_check(KSPSetOptionsPrefix(next->ksp,"eon_coupling_fsi_local_"),"FSI local prefix");
            petsc_check(KSPSetType(next->ksp,KSPFGMRES),"FSI local FGMRES");
            try{eonsim::configure_schur_solver(PETSC_COMM_SELF,next->ksp,layout,next->A);}
            catch(const std::runtime_error& ex){throw TrialFailure(std::string("Native FSI FieldSplit setup: ")+ex.what());}
            KSPType method=nullptr;PC pc=nullptr;PCType type=nullptr;
            petsc_check(KSPGetType(next->ksp,&method),"FSI local method");
            petsc_check(KSPGetPC(next->ksp,&pc),"FSI local PC");
            petsc_check(PCGetType(pc,&type),"FSI local PC type");
            if(!method||std::string(method)!=KSPFGMRES||!type||std::string(type)!=PCFIELDSPLIT)
                throw TrialFailure("Native FSI local solver policy was overridden");
            petsc_check(KSPSetPCSide(next->ksp,PC_RIGHT),"FSI local right PC");
            petsc_check(KSPSetNormType(next->ksp,KSP_NORM_UNPRECONDITIONED),"FSI local norm");
            petsc_check(KSPGMRESSetRestart(next->ksp,std::min<PetscInt>(n,50)),"FSI local restart");
            petsc_check(KSPSetTolerances(next->ksp,1e-10,1e-14,PETSC_DEFAULT,300),"FSI local tolerances");
        }else{
            PetscBool available=PETSC_FALSE;
            petsc_check(MatGetFactorAvailable(next->A,MATSOLVERMUMPS,MAT_FACTOR_LU,&available),
                        "FSI sparse MatGetFactorAvailable");
            if(!available)throw TrialFailure("Native sparse reference PC requires PETSc MUMPS LU");
            petsc_check(KSPSetType(next->ksp,KSPPREONLY),"FSI sparse KSPPREONLY");
            PC pc=nullptr;
            petsc_check(KSPGetPC(next->ksp,&pc),"FSI sparse KSPGetPC");
            petsc_check(PCSetType(pc,PCLU),"FSI sparse PCLU");
            petsc_check(PCFactorSetMatSolverType(pc,MATSOLVERMUMPS),"FSI sparse MUMPS");
        }
        petsc_check(KSPSetInitialGuessNonzero(next->ksp,PETSC_FALSE),"FSI sparse zero initial guess");
        petsc_check(KSPSetUp(next->ksp),"FSI sparse KSPSetUp");
        factor_=std::move(next);
        ++stats_.setups;stats_.setup_seconds+=elapsed(start);
    }
public:
    static constexpr double absolute_tol=1e-12,relative_tol=1e-9;
    FsiSparseInverse(std::shared_ptr<const linearization::CsrFieldMatrix> a,std::size_t n,
        std::optional<linearization::FsiFieldPartition> fields={}):
        matrix_(std::move(a)),n_(n),fields_(std::move(fields)){
        if(!matrix_||n_==0||n_>2048)throw std::invalid_argument("Native FSI sparse inverse reference bound");
        linearization::validate_csr_field(n_,matrix_->row_offsets,matrix_->column_indices,matrix_->values);
        if(fields_)linearization::validate_fsi_field_partition(*fields_,n_);
        stats_.policy=fields_?NativeFsiSparseInverse::native_fieldsplit:NativeFsiSparseInverse::petsc_lu;
        stats_.unknowns=n_;stats_.nnz=matrix_->values.size();
        stats_.csr_payload_bytes=matrix_->row_offsets.size()*sizeof(std::size_t)+
            matrix_->column_indices.size()*sizeof(std::size_t)+matrix_->values.size()*sizeof(double);
        stats_.dense_payload_bytes=n_*n_*sizeof(double);
    }
    NativeFsiSparseInverseStats stats()const noexcept{return stats_;}
    Vector solve(const Vector& rhs){
        if(rhs.size()!=n_)throw std::invalid_argument("Native FSI sparse inverse RHS shape");
        linearization::finite_vector(rhs,"Nonfinite native FSI sparse RHS");
        require_petsc();
        std::call_once(once_,[this]{setup();});
        const auto start=Clock::now();
        auto& z=*factor_;
        PetscScalar* dst=nullptr;
        petsc_check(VecGetArray(z.b,&dst),"FSI sparse RHS array");
        std::copy(rhs.begin(),rhs.end(),dst);
        petsc_check(VecRestoreArray(z.b,&dst),"FSI sparse RHS restore");
        petsc_check(VecSet(z.x,0.),"FSI sparse zero correction");
        petsc_check(KSPSolve(z.ksp,z.b,z.x),"FSI sparse KSPSolve");
        KSPConvergedReason reason;
        petsc_check(KSPGetConvergedReason(z.ksp,&reason),"FSI sparse convergence reason");
        if(reason<=0)throw TrialFailure("Native FSI sparse inverse did not converge");
        PetscInt iterations=0;
        petsc_check(KSPGetIterationNumber(z.ksp,&iterations),"FSI local iterations");
        if(iterations<0||(fields_&&linearization::action_norm(rhs)>1e-14&&iterations==0))
            throw TrialFailure("Native FSI local iteration receipt missing");
        Vector x(n_);
        const PetscScalar* src=nullptr;
        petsc_check(VecGetArrayRead(z.x,&src),"FSI sparse solution array");
        std::copy_n(src,n_,x.begin());
        petsc_check(VecRestoreArrayRead(z.x,&src),"FSI sparse solution restore");
        linearization::finite_vector(x,"Nonfinite FSI sparse correction");
        // Recompute A*x-rhs with original CSR, not the factor or KSP norm.
        const auto& a=*matrix_;
        Vector residual(n_);
        for(std::size_t i=0;i<n_;++i){
            for(std::size_t k=a.row_offsets[i];k<a.row_offsets[i+1];++k)
                residual[i]+=a.values[k]*x[a.column_indices[k]];
            residual[i]-=rhs[i];
        }
        const double limit=absolute_tol+relative_tol*linearization::action_norm(rhs);
        const double actual=linearization::action_norm(residual);
        if(!std::isfinite(limit)||actual>limit)
            throw TrialFailure("Native FSI sparse inverse true residual above tolerance");
        ++stats_.solves;
        stats_.last_iterations=static_cast<std::size_t>(iterations);
        stats_.total_iterations+=stats_.last_iterations;
        stats_.last_true_residual=actual;
        stats_.solve_seconds+=elapsed(start);
        return x;
    }
};
} // namespace eon::cardio::coupling::detail
