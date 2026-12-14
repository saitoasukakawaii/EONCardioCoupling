#include <eoncardiocoupling/distributed_reduced.hpp>
#include "petsc_solver.hpp"
#include <exception>
#include <set>

namespace eon::cardio::coupling::linearization {
namespace {
using detail::petsc_check;
using detail::petsc_index;

void mpi_check(int code){if(code!=MPI_SUCCESS)throw TrialFailure("Distributed reduced MPI operation failed");}

// Finish all rank-local validation/callbacks before the next collective.
// Preserve the local exception; peers receive an explicit remote failure.
template<class F>void local_stage(MPI_Comm comm,F&& f){
    std::exception_ptr error;
    try{f();}catch(...){error=std::current_exception();}
    int bad=error?1:0,any=0;
    mpi_check(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
    if(error)std::rethrow_exception(error);
    if(any)throw TrialFailure("Distributed reduced peer rejected a local stage");
}
void assemble(Vec v){
    petsc_check(VecAssemblyBegin(v),"VecAssemblyBegin");
    petsc_check(VecAssemblyEnd(v),"VecAssemblyEnd");
}
Vector read(Vec v){
    PetscInt n=0;petsc_check(VecGetLocalSize(v,&n),"VecGetLocalSize");
    Vector a(static_cast<std::size_t>(n));const PetscScalar* p=nullptr;
    petsc_check(VecGetArrayRead(v,&p),"VecGetArrayRead");
    if(n)std::copy_n(p,a.size(),a.begin());
    petsc_check(VecRestoreArrayRead(v,&p),"VecRestoreArrayRead");return a;
}
struct Objects {
    Mat A=nullptr;Vec b=nullptr,x=nullptr,residual=nullptr,degree=nullptr,diagonal=nullptr,slots=nullptr;
    IS from=nullptr,to=nullptr;VecScatter scatter=nullptr;KSP ksp=nullptr;
    ~Objects(){
        if(ksp)KSPDestroy(&ksp);if(A)MatDestroy(&A);
        if(scatter)VecScatterDestroy(&scatter);
        if(from)ISDestroy(&from);if(to)ISDestroy(&to);if(slots)VecDestroy(&slots);
        if(diagonal)VecDestroy(&diagonal);if(degree)VecDestroy(&degree);
        if(residual)VecDestroy(&residual);if(x)VecDestroy(&x);if(b)VecDestroy(&b);
    }
    Objects()=default;Objects(const Objects&)=delete;Objects& operator=(const Objects&)=delete;
};
struct Context {
    MPI_Comm comm;
    const std::vector<DomainActions>& domains;
    const std::vector<std::vector<std::size_t>>& map;
    Objects* objects=nullptr;
    std::vector<std::vector<std::size_t>> local_slots;
    std::vector<Vector> offset;
    std::exception_ptr error;
    std::size_t calls=0;

    Vector gather(Vec v){
        auto& z=*objects;
        petsc_check(VecScatterBegin(z.scatter,v,z.slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterBegin");
        petsc_check(VecScatterEnd(z.scatter,v,z.slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterEnd");
        return read(z.slots);
    }
    Vector pressure(std::size_t k,const Vector& values)const{
        Vector local;local.reserve(local_slots[k].size());
        for(auto j:local_slots[k])local.push_back(values[j]);
        return local;
    }
    void add(Vec v,std::size_t k,const Vector& local,double scale=1.)const{
        for(std::size_t i=0;i<local.size();++i){
            const auto j=petsc_index(map[k][i]);
            const double value=scale*local[i];
            if(!std::isfinite(value))throw TrialFailure("Nonfinite distributed contribution");
            petsc_check(VecSetValue(v,j,value,ADD_VALUES),"VecSetValue");
        }
    }
    Vector response(std::size_t k,const Vector& p)const{
        const auto& a=domains[k];
        auto b=checked_action(a.B,p,a.residual.size(),"Invalid distributed F_p");
        for(auto& v:b)v=-v;
        return checked_internal_solve(a,b);
    }
    void apply(Vec in,Vec out){
        ++calls;
        Vector values;
        // Scatter is collective and the local copy is checked before the
        // next stage. Empty-domain ranks still enter every collective.
        petsc_check(VecScatterBegin(objects->scatter,in,objects->slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterBegin");
        petsc_check(VecScatterEnd(objects->scatter,in,objects->slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterEnd");
        petsc_check(VecSet(out,0.),"VecSet");
        local_stage(comm,[&]{
            values=read(objects->slots);finite_vector(values,"Nonfinite distributed pressure");
            for(std::size_t k=0;k<domains.size();++k){
                const auto& a=domains[k];const auto p=pressure(k,values),dx=response(k,p);
                auto c=checked_action(a.C,dx,a.volume.size(),"Invalid distributed V_x");
                const auto d=checked_action(a.D,p,a.volume.size(),"Invalid distributed V_p");
                for(std::size_t j=0;j<c.size();++j)c[j]+=d[j];
                add(out,k,c);
            }
        });
        assemble(out);
    }
};
PetscErrorCode mult(Mat A,Vec in,Vec out)noexcept{
    void* ptr=nullptr;const auto err=MatShellGetContext(A,&ptr);if(err)return err;
    if(!ptr)return PETSC_ERR_ARG_NULL;
    auto& c=*static_cast<Context*>(ptr);
    try{c.apply(in,out);return 0;}
    catch(...){if(!c.error)c.error=std::current_exception();return PETSC_ERR_LIB;}
}
PetscErrorCode pc_apply(PC pc,Vec in,Vec out)noexcept{
    void* ptr=nullptr;const auto err=PCShellGetContext(pc,&ptr);if(err)return err;
    return ptr?VecPointwiseDivide(out,in,static_cast<Vec>(ptr)):PETSC_ERR_ARG_NULL;
}
double global_norm(Vec v){
    PetscReal n=0;petsc_check(VecNorm(v,NORM_2,&n),"VecNorm");
    if(!std::isfinite(n))throw TrialFailure("Nonfinite distributed norm");
    return n;
}
} // namespace

DistributedReducedResult solve_distributed_reduced_petsc(MPI_Comm comm,std::size_t global_junctions,
    const std::vector<DomainActions>& domains,const std::vector<std::vector<std::size_t>>& map,
    const DistributedReducedOptions& o){
    detail::require_petsc();
    if(comm==MPI_COMM_NULL)throw std::invalid_argument("Null distributed communicator");
    local_stage(comm,[&]{
        if(!global_junctions||domains.size()!=map.size()||!o.restart||!o.max_iterations||
           !std::isfinite(o.relative_tol)||o.relative_tol<=0.||o.relative_tol>=1.||
           !std::isfinite(o.absolute_tol_m3)||o.absolute_tol_m3<0.||
           (o.method!=ReducedKrylov::gmres&&o.method!=ReducedKrylov::fgmres)||
           (!o.jacobi&&!o.diagonal_contributions.empty()))
            throw std::invalid_argument("Invalid distributed reduced options");
        petsc_index(global_junctions);petsc_index(o.restart);petsc_index(o.max_iterations);
        for(std::size_t k=0;k<domains.size();++k){
            validate(domains[k]);
            if(map[k].size()!=domains[k].volume.size())throw std::invalid_argument("Distributed port map shape");
            for(auto j:map[k])if(j>=global_junctions)throw std::invalid_argument("Distributed junction out of range");
        }
        for(const auto& [j,v]:o.diagonal_contributions)
            if(j>=global_junctions||!std::isfinite(v))throw std::invalid_argument("Invalid distributed diagonal entry");
    });
    const unsigned long long ints[]{static_cast<unsigned long long>(global_junctions),
        static_cast<unsigned long long>(o.restart),static_cast<unsigned long long>(o.max_iterations),
        static_cast<unsigned long long>(o.method),static_cast<unsigned long long>(o.jacobi)};
    unsigned long long ilo[5],ihi[5];
    mpi_check(MPI_Allreduce(ints,ilo,5,MPI_UNSIGNED_LONG_LONG,MPI_MIN,comm));
    mpi_check(MPI_Allreduce(ints,ihi,5,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm));
    const double reals[]{o.relative_tol,o.absolute_tol_m3};double rlo[2],rhi[2];
    mpi_check(MPI_Allreduce(reals,rlo,2,MPI_DOUBLE,MPI_MIN,comm));
    mpi_check(MPI_Allreduce(reals,rhi,2,MPI_DOUBLE,MPI_MAX,comm));
    if(!std::equal(ilo,ilo+5,ihi)||!std::equal(rlo,rlo+2,rhi))
        throw std::invalid_argument("Distributed solver scalar options differ by rank");

    Context ctx{comm,domains,map,nullptr,{},{},{},0};
    Objects z;ctx.objects=&z;
    const auto n=petsc_index(global_junctions);
    petsc_check(VecCreateMPI(comm,PETSC_DECIDE,n,&z.b),"VecCreateMPI");
    petsc_check(VecDuplicate(z.b,&z.x),"VecDuplicate x");
    petsc_check(VecDuplicate(z.b,&z.residual),"VecDuplicate residual");
    petsc_check(VecDuplicate(z.b,&z.degree),"VecDuplicate degree");
    PetscInt owned=0,first=0,last=0;
    petsc_check(VecGetLocalSize(z.b,&owned),"VecGetLocalSize");
    petsc_check(VecGetOwnershipRange(z.b,&first,&last),"VecGetOwnershipRange");

    // Unique local port indices only. No allgather of the interface vector.
    std::vector<PetscInt> indices;
    local_stage(comm,[&]{
        std::set<std::size_t> keys;
        for(const auto& m:map)keys.insert(m.begin(),m.end());
        for(auto j:keys)indices.push_back(petsc_index(j));
        petsc_index(indices.size());
        ctx.local_slots.reserve(map.size());
        for(const auto& m:map){
            std::vector<std::size_t> s;
            for(auto j:m)s.push_back(static_cast<std::size_t>(
                std::lower_bound(indices.begin(),indices.end(),petsc_index(j))-indices.begin()));
            ctx.local_slots.push_back(std::move(s));
        }
    });
    const auto count=petsc_index(indices.size());
    petsc_check(VecCreateSeq(PETSC_COMM_SELF,count,&z.slots),"VecCreateSeq slots");
    petsc_check(ISCreateGeneral(PETSC_COMM_SELF,count,indices.data(),PETSC_COPY_VALUES,&z.from),"ISCreateGeneral");
    petsc_check(ISCreateStride(PETSC_COMM_SELF,count,0,1,&z.to),"ISCreateStride");
    petsc_check(VecScatterCreate(z.b,z.from,z.slots,z.to,&z.scatter),"VecScatterCreate");
    petsc_check(VecSet(z.degree,0.),"VecSet degree");
    local_stage(comm,[&]{
        for(std::size_t k=0;k<map.size();++k)ctx.add(z.degree,k,Vector(map[k].size(),1.));
    });
    assemble(z.degree);
    local_stage(comm,[&]{
        for(auto d:read(z.degree))if(!std::isfinite(d)||d<2.)throw std::invalid_argument("Distributed junction needs at least two ports");
    });
    petsc_check(VecSet(z.b,0.),"VecSet rhs");
    local_stage(comm,[&]{
        for(std::size_t k=0;k<domains.size();++k){
            const auto& a=domains[k];auto f=a.residual;for(auto& v:f)v=-v;
            ctx.offset.push_back(checked_internal_solve(a,f));
            auto c=checked_action(a.C,ctx.offset.back(),a.volume.size(),"Invalid distributed V_x");
            for(std::size_t j=0;j<c.size();++j)c[j]+=a.volume[j];
            ctx.add(z.b,k,c,-1.);
        }
    });
    assemble(z.b);
    if(o.jacobi){
        petsc_check(VecDuplicate(z.b,&z.diagonal),"VecDuplicate diagonal");
        petsc_check(VecSet(z.diagonal,0.),"VecSet diagonal");
        local_stage(comm,[&]{
            for(const auto& [j,v]:o.diagonal_contributions)
                petsc_check(VecSetValue(z.diagonal,petsc_index(j),v,ADD_VALUES),"VecSetValue diagonal");
        });
        assemble(z.diagonal);
        local_stage(comm,[&]{
            for(auto v:read(z.diagonal))if(!std::isfinite(v)||v==0.)throw TrialFailure("Missing/singular distributed Jacobi diagonal");
        });
    }
    petsc_check(MatCreateShell(comm,owned,owned,n,n,&ctx,&z.A),"MatCreateShell");
    petsc_check(MatShellSetOperation(z.A,MATOP_MULT,reinterpret_cast<void(*)(void)>(mult)),"MatShellSetOperation");
    petsc_check(VecSet(z.x,0.),"VecSet x");
    petsc_check(KSPCreate(comm,&z.ksp),"KSPCreate");
    petsc_check(KSPSetOperators(z.ksp,z.A,z.A),"KSPSetOperators");
    petsc_check(KSPSetType(z.ksp,o.method==ReducedKrylov::fgmres?KSPFGMRES:KSPGMRES),"KSPSetType");
    petsc_check(KSPGMRESSetRestart(z.ksp,petsc_index(std::min(global_junctions,o.restart))),"KSPGMRESSetRestart");
    PC pc=nullptr;petsc_check(KSPGetPC(z.ksp,&pc),"KSPGetPC");
    if(o.jacobi){
        petsc_check(PCSetType(pc,PCSHELL),"PCSetType shell");
        petsc_check(PCShellSetContext(pc,z.diagonal),"PCShellSetContext");
        petsc_check(PCShellSetApply(pc,pc_apply),"PCShellSetApply");
    }else petsc_check(PCSetType(pc,PCNONE),"PCSetType none");
    petsc_check(KSPSetPCSide(z.ksp,PC_RIGHT),"KSPSetPCSide");
    petsc_check(KSPSetNormType(z.ksp,KSP_NORM_UNPRECONDITIONED),"KSPSetNormType");
    petsc_check(KSPSetTolerances(z.ksp,o.relative_tol,o.absolute_tol_m3,PETSC_DEFAULT,petsc_index(o.max_iterations)),"KSPSetTolerances");
    const auto err=KSPSolve(z.ksp,z.b,z.x);
    if(ctx.error)std::rethrow_exception(ctx.error);
    petsc_check(err,"KSPSolve");
    KSPConvergedReason reason;PetscInt it=0;
    petsc_check(KSPGetConvergedReason(z.ksp,&reason),"KSPGetConvergedReason");
    petsc_check(KSPGetIterationNumber(z.ksp,&it),"KSPGetIterationNumber");
    if(reason<=0||it<0)throw TrialFailure("Distributed reduced Krylov divergence");
    DistributedReducedResult result;
    result.iterations=static_cast<std::size_t>(it);result.matvecs=ctx.calls;result.local_pressure_slots=indices.size();
    result.first_junction=static_cast<std::size_t>(first);
    const double limit=std::max(o.absolute_tol_m3,o.relative_tol*global_norm(z.b));
    if(!std::isfinite(limit))throw TrialFailure("Nonfinite distributed convergence limit");
    // Recompute unpreconditioned Schur residual, then independently recover
    // internal corrections and recompute the uneliminated junction balance.
    ctx.apply(z.x,z.residual);
    petsc_check(VecAXPY(z.residual,-1.,z.b),"VecAXPY");
    result.global_true_residual_m3=global_norm(z.residual);
    if(result.global_true_residual_m3>limit)throw TrialFailure("Distributed reduced true residual above tolerance");
    petsc_check(VecScatterBegin(z.scatter,z.x,z.slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterBegin recovery");
    petsc_check(VecScatterEnd(z.scatter,z.x,z.slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterEnd recovery");
    petsc_check(VecSet(z.residual,0.),"VecSet residual");
    local_stage(comm,[&]{
        result.owned_pressure_pa=read(z.x);finite_vector(result.owned_pressure_pa,"Nonfinite distributed correction");
        const auto local=read(z.slots);
        for(std::size_t k=0;k<domains.size();++k){
            const auto& a=domains[k];const auto p=ctx.pressure(k,local);
            result.local_port_pressure_pa.push_back(p);
            auto dx=ctx.response(k,p);for(std::size_t i=0;i<dx.size();++i)dx[i]+=ctx.offset[k][i];
            finite_vector(dx,"Nonfinite distributed internal correction");
            auto r=checked_action(a.A,dx,a.residual.size(),"Invalid distributed F_x");
            const auto b=checked_action(a.B,p,a.residual.size(),"Invalid distributed F_p");
            for(std::size_t i=0;i<r.size();++i)r[i]+=a.residual[i]+b[i];
            finite_vector(r,"Nonfinite distributed full internal residual");
            auto c=checked_action(a.C,dx,a.volume.size(),"Invalid distributed V_x");
            const auto d=checked_action(a.D,p,a.volume.size(),"Invalid distributed V_p");
            for(std::size_t j=0;j<c.size();++j)c[j]+=a.volume[j]+d[j];
            ctx.add(z.residual,k,c);
            result.local_state.push_back(std::move(dx));result.local_internal_residual.push_back(std::move(r));
        }
    });
    assemble(z.residual);
    result.global_full_junction_residual_m3=global_norm(z.residual);
    if(result.global_full_junction_residual_m3>limit)throw TrialFailure("Distributed full junction residual above tolerance");
    local_stage(comm,[&]{result.owned_junction_residual_m3=read(z.residual);});
    return result;
}
}
