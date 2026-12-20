#include <eoncardiocoupling/distributed_reduced.hpp>
#include <petscsys.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace eon::cardio::coupling;
using namespace eon::cardio::coupling::linearization;
void require(bool x,const char* s){if(!x)throw std::runtime_error(s);}
double expected(std::size_t j){return .25+std::sin(.013*double(j))+.1*std::cos(.11*double(j));}
void ring(MPI_Comm comm,std::size_t n,bool concentrated,std::ostream* raw,bool schur=false){
    int rank=0,size=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    const auto begin=concentrated?std::size_t{0}:n*static_cast<std::size_t>(rank)/size;
    const auto end=concentrated?(rank==0?n:std::size_t{0}):n*static_cast<std::size_t>(rank+1)/size;
    std::vector<DomainActions> a;std::vector<std::vector<std::size_t>> map;
    DistributedReducedOptions opts;opts.jacobi=true;
    if(concentrated||schur)opts.method=ReducedKrylov::fgmres;
    if(schur){opts.jacobi=false;for(std::size_t j=1;j<n;j+=2)opts.schur_retained_junctions.push_back(j);}
    for(std::size_t i=begin;i<end;++i){
        const auto j=(i+1)%n;const double x=expected(i),y=expected(j),f=.1+.01*(i%7);
        // Independent exact stencil: local S = [[2.7,-.1],[-.6,1.9]].
        // Choose volume so that the known global solution satisfies every
        // local uneliminated equation, including nonzero internal residual.
        DomainBlock b{{f},{-2.7*x+.1*y+.3*f,.6*x-1.9*y-.1*f},{{2.}},
            {{1.,-1.}},{{.6},{-.2}},{{3.,-.4},{-.7,2.}}};
        a.push_back(make_dense_actions(std::move(b)));map.push_back({i,j});
        if(schur){
            // Deliberately approximate P; the full nonsymmetric stencil
            // remains in the exact outer MatShell.
            opts.approximate_contributions.insert(opts.approximate_contributions.end(),
                {{i,i,2.7},{i,j,-.08},{j,i,-.45},{j,j,1.9}});
        }else{opts.diagonal_contributions.push_back({i,2.7});opts.diagonal_contributions.push_back({j,1.9});}
    }
    MPI_Barrier(comm);const double start=MPI_Wtime();
    const auto r=solve_distributed_reduced_petsc(comm,n,a,map,opts);
    const double elapsed=MPI_Wtime()-start;double wall=0.;MPI_Allreduce(&elapsed,&wall,1,MPI_DOUBLE,MPI_MAX,comm);
    double error=0.;int local_bad=0,global_bad=0;
    for(std::size_t k=0;k<r.owned_pressure_pa.size();++k)
        error=std::max(error,std::abs(r.owned_pressure_pa[k]-expected(r.first_junction+k)));
    for(std::size_t k=0;k<map.size();++k){
        const double f=.1+.01*(map[k][0]%7);
        const double state=-(f+expected(map[k][0])-expected(map[k][1]))/2.;
        error=std::max(error,std::abs(r.local_state[k][0]-state));
        if(std::abs(r.local_internal_residual[k][0])>=1e-12)local_bad=1;
    }
    double worst=0.;MPI_Allreduce(&error,&worst,1,MPI_DOUBLE,MPI_MAX,comm);
    require(worst<1e-8&&r.iterations>0&&r.matvecs>0,"distributed correction mismatch");
    if(r.local_pressure_slots>std::min(n,end-begin+(end>begin?1:0)))local_bad=1;
    MPI_Allreduce(&local_bad,&global_bad,1,MPI_INT,MPI_MAX,comm);
    require(!global_bad,"distributed local residual or pressure-slot constraint");
    if(schur){
        unsigned long long nz=r.local_pc_nonzeros,total=0;
        MPI_Allreduce(&nz,&total,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,comm);
        require(r.schur_pc_applications>0&&total<=3*n,"distributed Schur PC not exercised or unexpected matrix storage");
        if(rank==0)std::cout<<"distributed block Schur "<<n<<" junctions, "<<size<<" ranks, iterations="<<r.iterations
            <<", PC applications="<<r.schur_pc_applications<<", P nonzeros="<<total<<", error="<<worst<<"\n";
    }
    unsigned long long local=r.local_pressure_slots,max_slots=0,sum_slots=0;
    MPI_Allreduce(&local,&max_slots,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm);
    MPI_Allreduce(&local,&sum_slots,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,comm);
    if(raw)*raw<<n<<','<<size<<','<<concentrated<<','<<max_slots<<','<<sum_slots<<','<<r.iterations<<','<<r.matvecs<<','
        <<r.global_true_residual_m3<<','<<r.global_full_junction_residual_m3<<','<<worst<<','<<wall<<'\n';
}
int main(int argc,char** argv){
    if(argc!=2)return 2;
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        std::ofstream raw;if(rank==0){raw.open(argv[1]);raw<<std::setprecision(17)
            <<"junctions,ranks,concentrated,max_slots,sum_slots,iterations,matvecs,reduced_residual,full_residual,max_error,wall_s\n";}
        ring(comm,32,false,rank==0?&raw:nullptr);
        ring(comm,2048,false,rank==0?&raw:nullptr);
        ring(comm,8192,false,rank==0?&raw:nullptr);
        ring(comm,8,true,rank==0?&raw:nullptr); // ranks without a domain still own pressure rows
        ring(comm,32,false,nullptr,true);
        ring(comm,2048,false,nullptr,true);
        ring(comm,8,true,nullptr,true);
        DomainBlock b{{1.},{1.,-1.},{{2.}},{{1.,-1.}},{{1.},{-1.}},{{3.,0.},{0.,3.}}};
        std::vector<DomainActions> a;std::vector<std::vector<std::size_t>> map;
        if(rank==0){a.push_back(make_dense_actions(b));map.push_back({0,0});
            a[0].solve_A=[](const Vector&)->Vector{throw TrialFailure("injected rank-local failure");};}
        bool refused=false;
        try{solve_distributed_reduced_petsc(comm,1,a,map);}catch(const TrialFailure&){refused=true;}
        require(refused,"rank-local failure not synchronized");
        // Empty ranks must also treat a local callback error as terminal.
        if(rank==0)a[0].solve_A=[](const Vector&)->Vector{throw std::runtime_error("fatal callback");};
        int bad=1,any=0;
        try{solve_distributed_reduced_petsc(comm,1,a,map);}
        catch(const TrialFailure&){}
        catch(const std::runtime_error&){bad=0;}
        catch(...){}
        MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
        require(!any,"Fatal callback failure was not terminal on every rank");
        if(size>1){
            DistributedReducedOptions o;o.restart=rank==0?30:31;refused=false;
            try{solve_distributed_reduced_petsc(comm,1,a,map,o);}catch(const std::invalid_argument&){refused=true;}
            require(refused,"mismatched collective options accepted");
        }
        if(rank==0)map[0][0]=1;
        bad=1;
        try{solve_distributed_reduced_petsc(comm,1,a,map);}
        catch(const std::invalid_argument&){bad=0;}
        catch(...){}
        MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
        require(!any,"Rank-local invalid map must reject configuration on every rank");
        if(rank==0){raw.close();require(bool(raw),"distributed performance evidence write");}
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int global=0;MPI_Allreduce(&status,&global,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return global;
}
