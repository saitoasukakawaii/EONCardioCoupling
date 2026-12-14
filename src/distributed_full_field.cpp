#include <eoncardiocoupling/distributed_full_field.hpp>
#include "petsc_solver.hpp"
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <set>

namespace eon::cardio::coupling::linearization {
namespace {
using detail::petsc_check;using detail::petsc_index;
void mpi(int err){if(err!=MPI_SUCCESS)throw TrialFailure("Distributed full-field MPI failure");}
template<class F>void stage(MPI_Comm comm,F&& f){
    std::exception_ptr error;try{f();}catch(...){error=std::current_exception();}
    int bad=error?1:0,any=0;mpi(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
    if(error)std::rethrow_exception(error);
    if(any)throw TrialFailure("Distributed full-field peer rejected local stage");
}
bool positive(double x){return std::isfinite(x)&&x>0.;}
void assemble(Vec v){petsc_check(VecAssemblyBegin(v),"full VecAssemblyBegin");petsc_check(VecAssemblyEnd(v),"full VecAssemblyEnd");}
Vector read(Vec v){
    PetscInt n=0;petsc_check(VecGetLocalSize(v,&n),"full VecGetLocalSize");
    Vector out(static_cast<std::size_t>(n));const PetscScalar* x=nullptr;
    petsc_check(VecGetArrayRead(v,&x),"full VecGetArrayRead");
    if(n)std::copy_n(x,n,out.begin());
    petsc_check(VecRestoreArrayRead(v,&x),"full VecRestoreArrayRead");return out;
}
void write(Vec v,const Vector& x){
    PetscInt n=0;petsc_check(VecGetLocalSize(v,&n),"full local size");
    if(static_cast<std::size_t>(n)!=x.size())throw std::logic_error("Distributed full local vector shape");
    finite_vector(x,"Nonfinite distributed full local vector");
    PetscScalar* p=nullptr;petsc_check(VecGetArray(v,&p),"full VecGetArray");
    if(n)std::copy(x.begin(),x.end(),p);
    petsc_check(VecRestoreArray(v,&p),"full VecRestoreArray");
}
double norm(Vec v){
    PetscReal n=0;petsc_check(VecNorm(v,NORM_2,&n),"full VecNorm");
    if(!std::isfinite(n))throw TrialFailure("Nonfinite distributed full norm");return n;
}
struct Objects{
    Mat A=nullptr,S=nullptr;
    Vec rhs=nullptr,x=nullptr,residual=nullptr,slots=nullptr,prhs=nullptr,px=nullptr,pslots=nullptr;
    IS from=nullptr,to=nullptr,pfrom=nullptr;
    VecScatter scatter=nullptr,pscatter=nullptr;
    KSP outer=nullptr,schur=nullptr;
    Objects()=default;Objects(const Objects&)=delete;Objects& operator=(const Objects&)=delete;
    ~Objects(){
        if(outer)KSPDestroy(&outer);if(schur)KSPDestroy(&schur);
        if(A)MatDestroy(&A);if(S)MatDestroy(&S);
        if(scatter)VecScatterDestroy(&scatter);if(pscatter)VecScatterDestroy(&pscatter);
        if(from)ISDestroy(&from);if(to)ISDestroy(&to);if(pfrom)ISDestroy(&pfrom);
        for(Vec* v:{&rhs,&x,&residual,&slots,&prhs,&px,&pslots})if(*v)VecDestroy(v);
    }
};
struct Context {
    MPI_Comm comm;
    const std::vector<DomainActions>& domains;
    const std::vector<std::vector<std::size_t>>& map;
    const std::vector<FullFieldInitial>& scales;
    const DistributedFullFieldOptions& o;
    Objects& z;
    std::vector<std::size_t> offset{0},pfirst,rankfirst,rankstates,ids;
    std::vector<std::vector<std::size_t>> local_slots;
    std::size_t ns=0,np=0,first=0,total=0,calls=0,pc_calls=0,schur_nonzeros=0;
    std::exception_ptr failure;
    std::size_t global_p(std::size_t j)const{
        const auto rank=static_cast<std::size_t>(std::upper_bound(pfirst.begin(),pfirst.end(),j)-pfirst.begin()-1);
        return rankfirst[rank]+rankstates[rank]+j-pfirst[rank];
    }
    Vector gather(Vec in,bool pressure_only=false)const{
        auto s=pressure_only?z.pscatter:z.scatter;
        auto v=pressure_only?z.pslots:z.slots;
        petsc_check(VecScatterBegin(s,in,v,INSERT_VALUES,SCATTER_FORWARD),"full VecScatterBegin");
        petsc_check(VecScatterEnd(s,in,v,INSERT_VALUES,SCATTER_FORWARD),"full VecScatterEnd");
        return read(v);
    }
    Vector p(std::size_t k,const Vector& slots)const{
        Vector out;out.reserve(local_slots[k].size());
        for(auto j:local_slots[k])out.push_back(slots[j]*o.pressure_scale_pa);
        return out;
    }
    Vector state(std::size_t k,const Vector& x,bool residual_units=false)const{
        Vector y(x.begin()+offset[k],x.begin()+offset[k+1]);
        const auto& scale=residual_units?scales[k].residual_scale:scales[k].variable_scale;
        for(std::size_t i=0;i<y.size();++i)y[i]*=scale[i];
        return y;
    }
    void add(Vec v,std::size_t k,const Vector& y,double scale,bool pressure_only)const{
        for(std::size_t i=0;i<y.size();++i){
            const double a=scale*y[i];if(!std::isfinite(a))throw TrialFailure("Nonfinite full junction contribution");
            const auto j=pressure_only?map[k][i]:global_p(map[k][i]);
            petsc_check(VecSetValue(v,petsc_index(j),a,ADD_VALUES),"full VecSetValue");
        }
    }
    void apply(Vec in,Vec out){
        ++calls;const auto slots=gather(in);
        std::vector<Vector> exchange(domains.size());Vector local(ns+np);
        stage(comm,[&]{
            const auto x=read(in);
            for(std::size_t k=0;k<domains.size();++k){
                const auto& d=domains[k];const auto dx=state(k,x),dp=p(k,slots);
                auto a=checked_action(d.A,dx,dx.size(),"Distributed full A");
                const auto b=checked_action(d.B,dp,dx.size(),"Distributed full B");
                auto c=checked_action(d.C,dx,dp.size(),"Distributed full C");
                const auto e=checked_action(d.D,dp,dp.size(),"Distributed full D");
                for(std::size_t i=0;i<a.size();++i)local[offset[k]+i]=(a[i]+b[i])/scales[k].residual_scale[i];
                for(std::size_t i=0;i<c.size();++i)c[i]+=e[i];
                exchange[k]=std::move(c);
            }
            write(out,local);
            for(std::size_t k=0;k<domains.size();++k)add(out,k,exchange[k],1./o.volume_scale_m3,false);
        });
        assemble(out);
    }
    void pc_apply(Vec in,Vec out){
        ++pc_calls;
        std::vector<Vector> y(domains.size());
        stage(comm,[&]{
            const auto rhs=read(in);Vector prhs(rhs.begin()+ns,rhs.end());write(z.prhs,prhs);
            for(std::size_t k=0;k<domains.size();++k){
                const auto& d=domains[k];const auto b=state(k,rhs,true);
                y[k]=checked_action(d.solve_A,b,b.size(),"Full PC local inverse");
                const auto c=checked_action(d.C,y[k],d.volume.size(),"Full PC C");
                add(z.prhs,k,c,-1./o.volume_scale_m3,true);
            }
        });
        assemble(z.prhs);
        petsc_check(VecSet(z.px,0.),"full PC zero pressure");
        petsc_check(KSPSolve(z.schur,z.prhs,z.px),"full PC Schur solve");
        KSPConvergedReason reason;petsc_check(KSPGetConvergedReason(z.schur,&reason),"full PC Schur reason");
        stage(comm,[&]{if(reason<=0)throw TrialFailure("Distributed full Schur PC failed");});
        const auto slots=gather(z.px,true);
        stage(comm,[&]{
            Vector local(ns+np);const auto owned=read(z.px);
            for(std::size_t k=0;k<domains.size();++k){
                const auto& d=domains[k];const auto dp=p(k,slots);
                const auto b=checked_action(d.B,dp,y[k].size(),"Full PC B");
                const auto v=checked_action(d.solve_A,b,b.size(),"Full PC back substitution");
                for(std::size_t i=0;i<v.size();++i)local[offset[k]+i]=(y[k][i]-v[i])/scales[k].variable_scale[i];
            }
            std::copy(owned.begin(),owned.end(),local.begin()+ns);write(out,local);
        });
    }
};
PetscErrorCode mult(Mat A,Vec in,Vec out)noexcept{
    void* ptr=nullptr;auto err=MatShellGetContext(A,&ptr);if(err)return err;if(!ptr)return PETSC_ERR_ARG_NULL;
    auto& c=*static_cast<Context*>(ptr);
    try{c.apply(in,out);return 0;}catch(...){if(!c.failure)c.failure=std::current_exception();return PETSC_ERR_LIB;}
}
PetscErrorCode pc_mult(PC pc,Vec in,Vec out)noexcept{
    void* ptr=nullptr;auto err=PCShellGetContext(pc,&ptr);if(err)return err;if(!ptr)return PETSC_ERR_ARG_NULL;
    auto& c=*static_cast<Context*>(ptr);
    try{c.pc_apply(in,out);return 0;}catch(...){if(!c.failure)c.failure=std::current_exception();return PETSC_ERR_LIB;}
}
}
DistributedFullFieldResult solve_distributed_full_field_petsc(MPI_Comm comm,std::size_t junctions,
    const std::vector<DomainActions>& domains,const std::vector<std::vector<std::size_t>>& map,
    const std::vector<FullFieldInitial>& scales,const DistributedFullFieldOptions& o){
    detail::require_petsc();if(comm==MPI_COMM_NULL)throw std::invalid_argument("Null full-field communicator");
    int rank=0,size=0;mpi(MPI_Comm_rank(comm,&rank));mpi(MPI_Comm_size(comm,&size));
    Objects z;Context c{comm,domains,map,scales,o,z};
    const bool use_pc=o.pc!=FullFieldSchurPC::none;
    stage(comm,[&]{
        if(!junctions||domains.size()!=map.size()||domains.size()!=scales.size()||
           !positive(o.pressure_scale_pa)||!positive(o.volume_scale_m3)||
           !positive(o.relative_tol)||o.relative_tol>=1.||!std::isfinite(o.absolute_tol)||o.absolute_tol<0.||
           !o.restart||!o.max_iterations||!o.max_pc_ports_per_domain||
           (o.pc!=FullFieldSchurPC::none&&o.pc!=FullFieldSchurPC::rank_block_jacobi&&o.pc!=FullFieldSchurPC::gamg))
            throw std::invalid_argument("Invalid distributed full-field options");
        petsc_index(junctions);petsc_index(o.restart);petsc_index(o.max_iterations);
        std::set<std::size_t> ids;
        for(std::size_t k=0;k<domains.size();++k){
            const auto& d=domains[k];const auto& s=scales[k];const auto n=d.residual.size(),m=d.volume.size();
            if(!m||!d.A||!d.B||!d.C||!d.D||map[k].size()!=m||s.state.size()!=n||
               s.variable_scale.size()!=n||s.residual_scale.size()!=n||
               (use_pc&&(!d.solve_A||m>o.max_pc_ports_per_domain)))
                throw std::invalid_argument("Invalid distributed full-field domain");
            finite_vector(d.residual,"Nonfinite distributed full internal residual");
            finite_vector(d.volume,"Nonfinite distributed full exchange");
            for(const auto* a:{&s.variable_scale,&s.residual_scale})
                for(double v:*a)if(!positive(v))throw std::invalid_argument("Invalid distributed full scaling");
            if(n>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max())-c.ns)
                throw std::invalid_argument("Local full-field layout overflow");
            c.ns+=n;c.offset.push_back(c.ns);
            for(auto j:map[k]){
                if(j>=junctions)throw std::invalid_argument("Distributed full junction out of range");
                ids.insert(j);
            }
        }
        c.ids.assign(ids.begin(),ids.end());petsc_index(c.ids.size());
        for(const auto& m:map){
            std::vector<std::size_t> row;
            for(auto j:m)row.push_back(static_cast<std::size_t>(std::lower_bound(c.ids.begin(),c.ids.end(),j)-c.ids.begin()));
            c.local_slots.push_back(std::move(row));
        }
    });
    // Collective scalar agreement before allocating any distributed objects.
    const unsigned long long ints[]{junctions,o.restart,o.max_iterations,o.max_pc_ports_per_domain,static_cast<unsigned long long>(o.pc)};
    unsigned long long lo[5],hi[5];
    mpi(MPI_Allreduce(ints,lo,5,MPI_UNSIGNED_LONG_LONG,MPI_MIN,comm));
    mpi(MPI_Allreduce(ints,hi,5,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm));
    const double real[]{o.pressure_scale_pa,o.volume_scale_m3,o.relative_tol,o.absolute_tol};double rl[4],rh[4];
    mpi(MPI_Allreduce(real,rl,4,MPI_DOUBLE,MPI_MIN,comm));mpi(MPI_Allreduce(real,rh,4,MPI_DOUBLE,MPI_MAX,comm));
    if(!std::equal(lo,lo+5,hi)||!std::equal(rl,rl+4,rh))throw std::invalid_argument("Full-field collective options differ");
    // Only O(ranks) metadata replicated, never physical field or pressure vectors.
    const unsigned long long local_count=c.ns;std::vector<unsigned long long> counts(size);
    mpi(MPI_Allgather(&local_count,1,MPI_UNSIGNED_LONG_LONG,counts.data(),1,MPI_UNSIGNED_LONG_LONG,comm));
    c.pfirst.push_back(0);c.rankfirst.push_back(0);
    const auto nproc=static_cast<std::size_t>(size);
    stage(comm,[&]{
        const auto limit=static_cast<std::size_t>(std::numeric_limits<PetscInt>::max());
        std::size_t total_states=0;
        for(std::size_t k=0;k<nproc;++k){
            const auto owned=junctions/nproc+(k<junctions%nproc?1u:0u);
            if(counts[k]>limit-total_states||counts[k]>limit-c.rankfirst.back()||
               owned>limit-c.rankfirst.back()-static_cast<std::size_t>(counts[k]))
                throw std::invalid_argument("Global distributed full-field layout overflow");
            total_states+=static_cast<std::size_t>(counts[k]);c.rankstates.push_back(static_cast<std::size_t>(counts[k]));
            c.pfirst.push_back(c.pfirst.back()+owned);
            c.rankfirst.push_back(c.rankfirst.back()+c.rankstates.back()+owned);
        }
        if(!total_states)throw std::invalid_argument("Distributed full-field requires internal DOFs");
        c.total=c.rankfirst.back();c.first=c.pfirst[rank];c.np=c.pfirst[rank+1]-c.first;
    });
    const auto n=petsc_index(c.total),local=petsc_index(c.ns+c.np);
    petsc_check(VecCreateMPI(comm,local,n,&z.rhs),"full VecCreateMPI");
    petsc_check(VecDuplicate(z.rhs,&z.x),"full VecDuplicate x");petsc_check(VecDuplicate(z.rhs,&z.residual),"full VecDuplicate residual");
    petsc_check(VecCreateMPI(comm,petsc_index(c.np),petsc_index(junctions),&z.prhs),"full pressure Vec");
    const auto count=petsc_index(c.ids.size());std::vector<PetscInt> from,pfrom;
    for(auto j:c.ids){from.push_back(petsc_index(c.global_p(j)));pfrom.push_back(petsc_index(j));}
    petsc_check(VecCreateSeq(PETSC_COMM_SELF,count,&z.slots),"full slots");
    petsc_check(ISCreateGeneral(PETSC_COMM_SELF,count,from.data(),PETSC_COPY_VALUES,&z.from),"full IS from");
    petsc_check(ISCreateStride(PETSC_COMM_SELF,count,0,1,&z.to),"full IS to");
    petsc_check(VecScatterCreate(z.rhs,z.from,z.slots,z.to,&z.scatter),"full scatter");
    // Count degree by global junction ID, including repeated local ports.
    petsc_check(VecSet(z.prhs,0.),"full degree zero");
    stage(comm,[&]{for(std::size_t k=0;k<domains.size();++k)c.add(z.prhs,k,Vector(map[k].size(),1.),1.,true);});
    assemble(z.prhs);
    stage(comm,[&]{for(auto x:read(z.prhs))if(!std::isfinite(x)||x<2.)throw std::invalid_argument("Full-field junction needs two or more ports");});
    stage(comm,[&]{
        Vector rhs(c.ns+c.np);
        for(std::size_t k=0;k<domains.size();++k)
            for(std::size_t i=0;i<domains[k].residual.size();++i)rhs[c.offset[k]+i]=-domains[k].residual[i]/scales[k].residual_scale[i];
        write(z.rhs,rhs);
        for(std::size_t k=0;k<domains.size();++k)c.add(z.rhs,k,domains[k].volume,-1./o.volume_scale_m3,false);
    });
    assemble(z.rhs);
    if(use_pc){
        petsc_check(VecDuplicate(z.prhs,&z.px),"full PC pressure x");
        petsc_check(VecCreateSeq(PETSC_COMM_SELF,count,&z.pslots),"full PC slots");
        petsc_check(ISCreateGeneral(PETSC_COMM_SELF,count,pfrom.data(),PETSC_COPY_VALUES,&z.pfrom),"full PC IS from");
        petsc_check(VecScatterCreate(z.prhs,z.pfrom,z.pslots,z.to,&z.pscatter),"full PC scatter");
        const auto j=petsc_index(junctions),owned=petsc_index(c.np);
        petsc_check(MatCreateAIJ(comm,owned,owned,j,j,std::min<PetscInt>(16,owned),nullptr,
            std::min<PetscInt>(16,j-owned),nullptr,&z.S),"full PC sparse Schur");
        petsc_check(MatSetOption(z.S,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE),"full PC allocation");
        stage(comm,[&]{
            for(std::size_t k=0;k<domains.size();++k){
                const auto& d=domains[k];const auto m=map[k].size(),n=d.residual.size();
                for(std::size_t b=0;b<m;++b){
                    Vector e(m);e[b]=o.pressure_scale_pa;
                    const auto v=checked_action(d.B,e,n,"full Schur B");
                    const auto x=checked_action(d.solve_A,v,n,"full Schur local inverse");
                    const auto y=checked_action(d.C,x,m,"full Schur C");
                    const auto q=checked_action(d.D,e,m,"full Schur D");
                    for(std::size_t a=0;a<m;++a){
                        const double value=(q[a]-y[a])/o.volume_scale_m3;
                        if(!std::isfinite(value))throw TrialFailure("Nonfinite full Schur contribution");
                        if(value!=0.)petsc_check(MatSetValue(z.S,petsc_index(map[k][a]),petsc_index(map[k][b]),value,ADD_VALUES),"full Schur entry");
                    }
                }
            }
        });
        petsc_check(MatAssemblyBegin(z.S,MAT_FINAL_ASSEMBLY),"full Schur assembly begin");
        petsc_check(MatAssemblyEnd(z.S,MAT_FINAL_ASSEMBLY),"full Schur assembly end");
        petsc_check(MatGetDiagonal(z.S,z.prhs),"full Schur diagonal");
        stage(comm,[&]{for(double x:read(z.prhs))if(!std::isfinite(x)||x==0.)throw TrialFailure("Missing full Schur diagonal");});
        MatInfo info{};petsc_check(MatGetInfo(z.S,MAT_LOCAL,&info),"full Schur nnz");c.schur_nonzeros=static_cast<std::size_t>(info.nz_used);
        petsc_check(KSPCreate(comm,&z.schur),"full Schur KSP");petsc_check(KSPSetOperators(z.schur,z.S,z.S),"full Schur operators");
        petsc_check(KSPSetType(z.schur,KSPPREONLY),"full Schur PREONLY");
        PC pc=nullptr;petsc_check(KSPGetPC(z.schur,&pc),"full Schur PC");
        petsc_check(PCSetType(pc,o.pc==FullFieldSchurPC::gamg?PCGAMG:PCBJACOBI),"full Schur PC type");
        petsc_check(KSPSetUp(z.schur),"full Schur setup");
    }
    petsc_check(MatCreateShell(comm,local,local,n,n,&c,&z.A),"full MatCreateShell");
    petsc_check(MatShellSetOperation(z.A,MATOP_MULT,reinterpret_cast<void(*)(void)>(mult)),"full MatShell MULT");
    petsc_check(VecSet(z.x,0.),"full zero correction");
    petsc_check(KSPCreate(comm,&z.outer),"full KSPCreate");petsc_check(KSPSetOperators(z.outer,z.A,z.A),"full KSP operators");
    petsc_check(KSPSetType(z.outer,KSPFGMRES),"full FGMRES");
    petsc_check(KSPGMRESSetRestart(z.outer,petsc_index(std::min(c.total,o.restart))),"full restart");
    PC pc=nullptr;petsc_check(KSPGetPC(z.outer,&pc),"full KSP PC");
    petsc_check(PCSetType(pc,use_pc?PCSHELL:PCNONE),"full PC type");
    if(use_pc){
        petsc_check(PCShellSetContext(pc,&c),"full PC context");
        petsc_check(PCShellSetApply(pc,pc_mult),"full PC apply");
    }
    petsc_check(KSPSetPCSide(z.outer,PC_RIGHT),"full PC side");
    petsc_check(KSPSetNormType(z.outer,KSP_NORM_UNPRECONDITIONED),"full norm type");
    petsc_check(KSPSetTolerances(z.outer,o.relative_tol,o.absolute_tol,PETSC_DEFAULT,petsc_index(o.max_iterations)),"full tolerances");
    const auto err=KSPSolve(z.outer,z.rhs,z.x);
    if(c.failure)std::rethrow_exception(c.failure);
    petsc_check(err,"distributed full KSPSolve");
    KSPConvergedReason reason;PetscInt iterations=0;
    petsc_check(KSPGetConvergedReason(z.outer,&reason),"full reason");
    petsc_check(KSPGetIterationNumber(z.outer,&iterations),"full iterations");
    if(reason<=0||iterations<0)throw TrialFailure("Distributed full FGMRES divergence");
    // Explicit true residual of the EXACT full operator, not Schur or PC norm.
    c.apply(z.x,z.residual);petsc_check(VecAXPY(z.residual,-1.,z.rhs),"full true residual");
    const double residual=norm(z.residual),limit=std::max(o.absolute_tol,o.relative_tol*norm(z.rhs));
    if(!std::isfinite(limit)||residual>limit)throw TrialFailure("Distributed full true residual above tolerance");
    const auto slots=c.gather(z.x);DistributedFullFieldResult out;
    stage(comm,[&]{
        const auto x=read(z.x),raw=read(z.residual);
        out.first_junction=c.first;out.global_dofs=c.total;out.local_state_dofs=c.ns;out.local_pressure_slots=c.ids.size();
        out.owned_pressure_pa.assign(x.begin()+c.ns,x.end());
        for(auto& v:out.owned_pressure_pa)v*=o.pressure_scale_pa;
        out.owned_junction_residual_m3.assign(raw.begin()+c.ns,raw.end());
        for(auto& v:out.owned_junction_residual_m3)v*=o.volume_scale_m3;
        for(std::size_t k=0;k<domains.size();++k){
            out.local_state.push_back(c.state(k,x));
            out.local_port_pressure_pa.push_back(c.p(k,slots));
            out.local_internal_residual.push_back(c.state(k,raw,true));
        }
        finite_vector(out.owned_pressure_pa,"Nonfinite distributed full pressure");
        finite_vector(out.owned_junction_residual_m3,"Nonfinite distributed full junction residual");
        for(const auto* rows:{&out.local_state,&out.local_port_pressure_pa,&out.local_internal_residual})
            for(const auto& v:*rows)finite_vector(v,"Nonfinite distributed full result");
    });
    out.true_scaled_residual=residual;out.iterations=static_cast<std::size_t>(iterations);out.matvecs=c.calls;
    out.pc_applications=c.pc_calls;out.local_schur_nonzeros=c.schur_nonzeros;return out;
}
}
