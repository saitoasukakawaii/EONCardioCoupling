#include <eoncardiocoupling/distributed_full_field.hpp>
#include <eoncardiocoupling/distributed_reduced.hpp>
#include <petscsys.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
using namespace eon::cardio::coupling;
using namespace eon::cardio::coupling::linearization;
void require(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
double pressure(std::size_t j){return 1.+.2*std::sin(.03*j);}
double state(std::size_t j){return .5+.1*std::cos(.13*j);}
void ring(MPI_Comm comm,std::size_t n,bool concentrated,std::ostream* raw){
    int rank=0,size=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    const auto begin=concentrated?std::size_t{0}:n*static_cast<std::size_t>(rank)/size;
    const auto end=concentrated?(rank==0?n:std::size_t{0}):n*static_cast<std::size_t>(rank+1)/size;
    std::vector<DomainActions> domains;std::vector<std::vector<std::size_t>> map;std::vector<FullFieldInitial> scales;
    for(std::size_t i=begin;i<end;++i){
        const auto j=(i+1)%n;const double x=state(i),p=pressure(i),q=pressure(j);
        domains.push_back(make_dense_actions(DomainBlock{{-2.*x-p+q},
            {-.2*x-3.*p+.4*q,.2*x+.4*p-3.*q},{{2.}},{{1.,-1.}},{{.2},{-.2}},{{3.,-.4},{-.4,3.}}}));
        map.push_back({i,j});scales.push_back({{0.},{.7+.01*(i%7)},{1.3+.01*(i%11)}});
    }
    DistributedReducedOptions reduced;reduced.relative_tol=1e-11;
    MPI_Barrier(comm);double start=MPI_Wtime();const auto rr=solve_distributed_reduced_petsc(comm,n,domains,map,reduced);
    double elapsed=MPI_Wtime()-start,reduced_wall=0.;MPI_Allreduce(&elapsed,&reduced_wall,1,MPI_DOUBLE,MPI_MAX,comm);
    for(auto method:{FullFieldSchurPC::none,FullFieldSchurPC::rank_block_jacobi,FullFieldSchurPC::gamg}){
        if(concentrated&&method==FullFieldSchurPC::gamg)continue;
        DistributedFullFieldOptions o;o.pc=method;o.pressure_scale_pa=2.;o.volume_scale_m3=.7;o.relative_tol=1e-11;
        auto exact=domains;
        if(method==FullFieldSchurPC::none)for(auto& d:exact)
            d.solve_A=[](const Vector&)->Vector{throw std::logic_error("Exact full operator called inverse");};
        MPI_Barrier(comm);start=MPI_Wtime();
        const auto r=solve_distributed_full_field_petsc(comm,n,exact,map,scales,o);
        elapsed=MPI_Wtime()-start;double wall=0.;MPI_Allreduce(&elapsed,&wall,1,MPI_DOUBLE,MPI_MAX,comm);
        double error=0.;
        for(std::size_t j=0;j<r.owned_pressure_pa.size();++j)
            error=std::max(error,std::abs(r.owned_pressure_pa[j]-pressure(r.first_junction+j)));
        for(std::size_t k=0;k<map.size();++k){
            error=std::max(error,std::abs(r.local_state[k][0]-state(map[k][0])));
            error=std::max(error,std::abs(r.local_state[k][0]-rr.local_state[k][0]));
            for(std::size_t j=0;j<2;++j)
                error=std::max(error,std::abs(r.local_port_pressure_pa[k][j]-rr.local_port_pressure_pa[k][j]));
            error=std::max(error,std::abs(r.local_internal_residual[k][0]));
        }
        for(double v:r.owned_junction_residual_m3)error=std::max(error,std::abs(v));
        double worst=0.;MPI_Allreduce(&error,&worst,1,MPI_DOUBLE,MPI_MAX,comm);
        unsigned long long nz=r.local_schur_nonzeros,global_nz=0,slots=r.local_pressure_slots,max_slots=0;
        MPI_Allreduce(&nz,&global_nz,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,comm);
        MPI_Allreduce(&slots,&max_slots,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm);
        int bad=!(worst<1e-7&&r.global_dofs==2*n&&r.local_state_dofs==end-begin&&
            r.local_pressure_slots<=std::min(n,end-begin+(end>begin?1:0))&&
            r.iterations>0&&r.matvecs>0&&global_nz<=3*n&&
            (method==FullFieldSchurPC::none?r.pc_applications==0:r.pc_applications>0));
        int any=0;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);require(!any,"Distributed full/reduced manufactured parity");
        if(raw)*raw<<n<<','<<size<<','<<concentrated<<','<<static_cast<int>(method)<<','<<r.global_dofs<<','<<max_slots<<','
            <<global_nz<<','<<r.iterations<<','<<r.matvecs<<','<<r.pc_applications<<','<<r.true_scaled_residual<<','<<worst<<','
            <<wall<<','<<rr.iterations<<','<<rr.matvecs<<','<<reduced_wall<<'\n';
    }
}
void singular(MPI_Comm comm){
    int rank=0,size=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    std::vector<DomainActions> d;std::vector<std::vector<std::size_t>> map;std::vector<FullFieldInitial> scales;
    if(rank==0){
        DomainActions a;a.residual={-2.};a.volume={-3.};
        a.A=[](const Vector&){return Vector{0.};};
        a.B=[](const Vector& x){return x;};a.C=[](const Vector& x){return x;};
        a.D=[](const Vector&){return Vector{0.};};
        a.solve_A=[](const Vector&)->Vector{throw std::logic_error("Singular A has no inverse");};
        d.push_back(a);map.push_back({0});scales.push_back({{0.},{1.},{1.}});
    }
    if(rank==(size==1?0:1)){
        DomainActions b;b.volume={-2.};b.A=[](const Vector&){return Vector{};};
        b.B=b.A;b.C=[](const Vector&){return Vector{0.};};b.D=[](const Vector& x){return x;};
        d.push_back(b);map.push_back({0});scales.push_back({{},{},{}});
    }
    DistributedFullFieldOptions o;o.pressure_scale_pa=1.;o.volume_scale_m3=1.;
    auto r=solve_distributed_full_field_petsc(comm,1,d,map,scales,o);
    int bad=0;if(rank==0&&(std::abs(r.local_state[0][0]-3.)>1e-10||std::abs(r.owned_pressure_pa[0]-2.)>1e-10))bad=1;
    int any=0;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);require(!any,"Singular internal block but invertible full system");
    if(size>1){
        if(rank==0)o.restart=51;bool refused=false;
        try{solve_distributed_full_field_petsc(comm,1,d,map,scales,o);}catch(const std::invalid_argument&){refused=true;}
        bad=!refused;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);require(!any,"Rank option mismatch not refused");
        o.restart=DistributedFullFieldOptions{}.restart;
    }
    // A configuration error outranks a simultaneous recoverable trial failure.
    // Ranks without domains participate in the same vote.
    if(rank==0)map[0][0]=1;
    if(rank==1)d[0].volume[0]=std::numeric_limits<double>::quiet_NaN();
    bad=1;
    try{solve_distributed_full_field_petsc(comm,1,d,map,scales,o);}
    catch(const std::invalid_argument&){bad=0;}
    catch(...){}
    MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
    require(!any,"Configuration error must override a peer trial failure on every rank");
}
int main(int argc,char** argv){
    if(argc!=2)return 2;if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,status=0;MPI_Comm_rank(comm,&rank);
    try{
        std::ofstream raw;if(rank==0){raw.open(argv[1]);if(!raw)throw std::runtime_error("Cannot open benchmark receipt");
            raw<<std::setprecision(17)<<"junctions,ranks,concentrated,pc,full_dofs,max_pressure_slots,schur_nnz,full_iterations,full_matvecs,pc_applications,true_scaled_residual,max_error,full_wall_s,reduced_iterations,reduced_matvecs,reduced_wall_s\n";}
        ring(comm,32,false,rank==0?&raw:nullptr);
        ring(comm,256,false,rank==0?&raw:nullptr);
        ring(comm,1024,false,rank==0?&raw:nullptr);
        ring(comm,8,true,rank==0?&raw:nullptr);
        singular(comm);
        if(rank==0)std::cout<<"Distributed full-field exact operator, Schur PC, manufactured reduced parity and singular A passed\n";
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int result=0;MPI_Allreduce(&status,&result,1,MPI_INT,MPI_MAX,comm);
    PetscFinalize();return result;
}
