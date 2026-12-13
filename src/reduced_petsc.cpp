#include <eoncardiocoupling/reduced_petsc.hpp>
#ifdef EON_COUPLING_HAS_PETSC
#include "petsc_solver.hpp"
#include <exception>

namespace eon::cardio::coupling::linearization {
namespace {
using detail::petsc_check;
using detail::petsc_index;
using detail::PetscSolveObjects;

void validate_options(const ReducedOperator& op,const ReducedPetscOptions& o){
    if((o.method!=ReducedKrylov::gmres&&o.method!=ReducedKrylov::fgmres)||
       !std::isfinite(o.relative_tol)||o.relative_tol<=0.||o.relative_tol>=1.||
       !std::isfinite(o.absolute_tol_m3)||o.absolute_tol_m3<0.||
       !o.restart||!o.max_iterations)
        throw std::invalid_argument("Invalid reduced PETSc tolerances or method");
    const bool assembled_pc=o.preconditioner==ReducedPC::jacobi||
                            o.preconditioner==ReducedPC::interface_schur;
    if(!assembled_pc&&o.preconditioner!=ReducedPC::none&&o.preconditioner!=ReducedPC::custom)
        throw std::invalid_argument("Invalid reduced PETSc preconditioner");
    if(assembled_pc){
        if(o.approximate.size()!=op.size())throw std::invalid_argument("Approximate reduced matrix size");
        for(const auto& row:o.approximate){
            if(row.empty())throw std::invalid_argument("Empty approximate reduced row");
            for(const auto& [j,v]:row)
                if(j>=op.size()||!std::isfinite(v))
                    throw std::invalid_argument("Invalid approximate reduced entry");
        }
    }else if(!o.approximate.empty())throw std::invalid_argument("Unused approximate matrix");
    if(o.preconditioner==ReducedPC::custom){
        if(o.method!=ReducedKrylov::fgmres||!o.custom_inverse)
            throw std::invalid_argument("Custom PC requires FGMRES and an inverse action");
    }else if(o.custom_inverse)throw std::invalid_argument("Unused custom inverse");
    if(o.preconditioner!=ReducedPC::interface_schur&&!o.schur_retained_junctions.empty())
        throw std::invalid_argument("Unused Schur retained set");
}

struct ActionContext {
    LinearAction apply;
    std::size_t n=0,calls=0;
    std::exception_ptr failure;
};

Vector read_vec(Vec v,std::size_t n){
    PetscInt local=0;
    petsc_check(VecGetLocalSize(v,&local),"VecGetLocalSize");
    if(local!=petsc_index(n))throw std::invalid_argument("PETSc local vector size");
    Vector result(n);
    const PetscScalar* p=nullptr;
    petsc_check(VecGetArrayRead(v,&p),"VecGetArrayRead");
    std::copy_n(p,n,result.begin());
    petsc_check(VecRestoreArrayRead(v,&p),"VecRestoreArrayRead");
    return result;
}
void write_vec(Vec v,const Vector& x){
    PetscInt local=0;
    petsc_check(VecGetLocalSize(v,&local),"VecGetLocalSize");
    if(local!=petsc_index(x.size()))throw std::invalid_argument("PETSc local output size");
    PetscScalar* p=nullptr;
    petsc_check(VecGetArray(v,&p),"VecGetArray");
    std::copy(x.begin(),x.end(),p);
    petsc_check(VecRestoreArray(v,&p),"VecRestoreArray");
}
PetscErrorCode dispatch(void* ptr,Vec input,Vec output) noexcept{
    if(!ptr)return PETSC_ERR_ARG_NULL;
    auto& c=*static_cast<ActionContext*>(ptr);
    try{
        ++c.calls;
        const auto x=read_vec(input,c.n);
        const auto y=checked_action(c.apply,x,c.n,"Invalid PETSc shell output");
        write_vec(output,y);
        return 0;
    }catch(...){
        // Never unwind C++ through PETSc C frames. Preserve the first error
        // and rethrow it on the C++ side after KSPSolve returns.
        if(!c.failure)c.failure=std::current_exception();
        return PETSC_ERR_LIB;
    }
}
PetscErrorCode mult(Mat mat,Vec x,Vec y) noexcept{
    void* ptr=nullptr;
    if(auto err=MatShellGetContext(mat,&ptr))return err;
    return dispatch(ptr,x,y);
}
PetscErrorCode pc_apply(PC pc,Vec x,Vec y) noexcept{
    void* ptr=nullptr;
    if(auto err=PCShellGetContext(pc,&ptr))return err;
    return dispatch(ptr,x,y);
}
} // namespace

bool reduced_petsc_available() noexcept{return true;}
ReducedPetscResult solve_reduced_petsc(const ReducedOperator& op,const ReducedPetscOptions& o){
    detail::require_petsc();
    validate_options(op,o);
    const auto n=petsc_index(op.size());
    ReducedPetscResult out;
    ActionContext mat_ctx{[&op](const Vector& x){return op.apply(x);},op.size(),0,{}};
    ActionContext pc_ctx{{},op.size(),0,{}};
    // These contexts and the factor must outlive all borrowed PETSc objects.
    if(o.preconditioner==ReducedPC::jacobi){
        Vector diagonal(op.size());
        for(std::size_t i=0;i<op.size();++i){
            const auto& row=o.approximate[i];
            const auto d=row.find(i);
            double scale=0.;for(const auto& entry:row)scale=std::max(scale,std::abs(entry.second));
            if(d==row.end()||!(std::abs(d->second)>32*std::numeric_limits<double>::epsilon()*scale))
                throw TrialFailure("Singular approximate Jacobi diagonal");
            diagonal[i]=d->second;
        }
        pc_ctx.apply=[diagonal=std::move(diagonal)](const Vector& x){
            Vector y=x;for(std::size_t i=0;i<y.size();++i)y[i]/=diagonal[i];return y;
        };
    }else if(o.preconditioner==ReducedPC::interface_schur){
        Options s;
        s.schur_retained_junctions=o.schur_retained_junctions;
        s.schur_interior_block_size=o.schur_interior_block_size;
        s.schur_max_retained=o.schur_max_retained;
        const auto factor=std::make_shared<const detail::InterfaceSchur>(o.approximate,s);
        out.schur_blocks=factor->block_count();
        out.schur_dropped_entries=factor->dropped_entries();
        pc_ctx.apply=[factor](const Vector& x){return factor->apply(x);};
    }else if(o.preconditioner==ReducedPC::custom)pc_ctx.apply=o.custom_inverse;

    PetscSolveObjects z;
    petsc_check(MatCreateShell(PETSC_COMM_SELF,n,n,n,n,&mat_ctx,&z.A),"MatCreateShell");
    petsc_check(MatShellSetOperation(z.A,MATOP_MULT,reinterpret_cast<void(*)(void)>(mult)),
                "MatShellSetOperation");
    petsc_check(VecCreateSeq(PETSC_COMM_SELF,n,&z.b),"VecCreateSeq");
    petsc_check(VecDuplicate(z.b,&z.x),"VecDuplicate");
    write_vec(z.b,op.rhs());
    petsc_check(VecSet(z.x,0.),"VecSet");
    petsc_check(KSPCreate(PETSC_COMM_SELF,&z.ksp),"KSPCreate");
    petsc_check(KSPSetOperators(z.ksp,z.A,z.A),"KSPSetOperators");
    petsc_check(KSPSetType(z.ksp,o.method==ReducedKrylov::fgmres?KSPFGMRES:KSPGMRES),"KSPSetType");
    petsc_check(KSPGMRESSetRestart(z.ksp,petsc_index(std::min(op.size(),o.restart))),"KSPGMRESSetRestart");
    PC pc=nullptr;
    petsc_check(KSPGetPC(z.ksp,&pc),"KSPGetPC");
    if(pc_ctx.apply){
        petsc_check(PCSetType(pc,PCSHELL),"PCSetType PCSHELL");
        petsc_check(PCShellSetContext(pc,&pc_ctx),"PCShellSetContext");
        petsc_check(PCShellSetApply(pc,pc_apply),"PCShellSetApply");
    }else petsc_check(PCSetType(pc,PCNONE),"PCSetType PCNONE");
    petsc_check(KSPSetPCSide(z.ksp,PC_RIGHT),"KSPSetPCSide");
    petsc_check(KSPSetNormType(z.ksp,KSP_NORM_UNPRECONDITIONED),"KSPSetNormType");
    petsc_check(KSPSetTolerances(z.ksp,o.relative_tol,o.absolute_tol_m3,
        PETSC_DEFAULT,petsc_index(o.max_iterations)),"KSPSetTolerances");
    const auto err=KSPSolve(z.ksp,z.b,z.x);
    if(mat_ctx.failure)std::rethrow_exception(mat_ctx.failure);
    if(pc_ctx.failure)std::rethrow_exception(pc_ctx.failure);
    petsc_check(err,"KSPSolve");
    KSPConvergedReason reason;
    PetscInt iterations=0;
    petsc_check(KSPGetConvergedReason(z.ksp,&reason),"KSPGetConvergedReason");
    petsc_check(KSPGetIterationNumber(z.ksp,&iterations),"KSPGetIterationNumber");
    if(reason<=0||iterations<0)
        throw TrialFailure("Reduced PETSc Krylov divergence, reason "+std::to_string(static_cast<int>(reason)));
    out.iterations=static_cast<std::size_t>(iterations);
    out.matvecs=mat_ctx.calls;
    out.pc_applications=pc_ctx.calls;

    const auto x=read_vec(z.x,op.size());
    auto r=op.apply(x);
    for(std::size_t i=0;i<r.size();++i)r[i]-=op.rhs()[i];
    const double limit=std::max(o.absolute_tol_m3,o.relative_tol*action_norm(op.rhs()));
    out.true_reduced_residual_m3=action_norm(r);
    if(!std::isfinite(limit)||out.true_reduced_residual_m3>limit)
        throw TrialFailure("Reduced PETSc true residual above tolerance");
    out.correction=op.recover(x);
    out.full_residual=op.residual(out.correction);
    if(action_norm(out.full_residual.junction)>limit)
        throw TrialFailure("Recovered junction residual above tolerance");
    return out;
}
} // namespace
#else
namespace eon::cardio::coupling::linearization {
bool reduced_petsc_available() noexcept{return false;}
ReducedPetscResult solve_reduced_petsc(const ReducedOperator&,const ReducedPetscOptions&){
    throw std::invalid_argument("EONCardioCoupling built without PETSc support");
}
}
#endif
