#include <eoncardiocoupling/team_coupler.hpp>
#include "petsc_solver.hpp"
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <fstream>
#include <iomanip>
#include <locale>
#include <sstream>
#include <cstdint>
#include <filesystem>

namespace eon::cardio::coupling {
namespace {
using detail::petsc_check;
using detail::petsc_index;
namespace lin=linearization;
void mpi(int code){if(code!=MPI_SUCCESS)throw std::runtime_error("Domain team MPI error");}
bool positive(double v){return std::isfinite(v)&&v>0.;}
// Each phase must itself be local or honor the collective contract of
// its communicator. Errors are voted before the next collective phase.
template<class F>void phase(MPI_Comm comm,F&& f){
    std::exception_ptr error;int code=0,all=0;
    try{f();}
    catch(const TrialFailure&){error=std::current_exception();code=1;}
    catch(const std::invalid_argument&){error=std::current_exception();code=2;}
    catch(...){error=std::current_exception();code=3;}
    mpi(MPI_Allreduce(&code,&all,1,MPI_INT,MPI_MAX,comm));
    if(!all)return;
    if(code==all&&error)std::rethrow_exception(error);
    if(all==1)throw TrialFailure("Another domain team rejected the trial");
    if(all==2)throw std::invalid_argument("Another domain team rejected configuration");
    throw std::runtime_error("Another domain team failed");
}
void agree(MPI_Comm comm,const Vector& v){
    phase(comm,[&]{if(v.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Domain team agreement count");lin::finite_vector(v,"Nonfinite team agreement");});
    const int n=static_cast<int>(v.size());int lo=0,hi=0;
    mpi(MPI_Allreduce(&n,&lo,1,MPI_INT,MPI_MIN,comm));
    mpi(MPI_Allreduce(&n,&hi,1,MPI_INT,MPI_MAX,comm));
    if(lo!=hi)throw std::invalid_argument("Domain team vector sizes differ");
    Vector root=v;mpi(MPI_Bcast(root.data(),n,MPI_DOUBLE,0,comm));
    phase(comm,[&]{if(root!=v)throw std::invalid_argument("Domain team values disagree");});
}
// Team descriptors are replicated within their native team; avoid a
// world gather of potentially large native checkpoint strings.
void agree_string(MPI_Comm comm,const std::string& value){
    phase(comm,[&]{if(value.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Checkpoint string exceeds MPI count");});
    const int n=static_cast<int>(value.size());int lo=0,hi=0;
    mpi(MPI_Allreduce(&n,&lo,1,MPI_INT,MPI_MIN,comm));
    mpi(MPI_Allreduce(&n,&hi,1,MPI_INT,MPI_MAX,comm));
    if(lo!=hi)throw std::invalid_argument("Checkpoint string sizes disagree");
    std::string root;
    phase(comm,[&]{root=value;});
    mpi(MPI_Bcast(root.data(),n,MPI_CHAR,0,comm));
    phase(comm,[&]{if(root!=value)throw std::invalid_argument("Checkpoint strings disagree");});
}
namespace fs=std::filesystem;
// Non-cryptographic accidental-corruption check on the exact payload
// bytes. Native backend checkpoint identities are validated separately.
std::uint64_t checksum(const std::string& value) noexcept{
    std::uint64_t h=14695981039346656037ULL;
    for(unsigned char c:value){h^=c;h*=1099511628211ULL;}
    return h;
}
void publish_file(const fs::path& path,const std::string& bytes){
    const auto tmp=fs::path(path.string()+".partial");
    if(fs::exists(path)||fs::exists(tmp))throw std::runtime_error("Checkpoint generation file already exists");
    std::ofstream out(tmp,std::ios::binary|std::ios::trunc);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.write(bytes.data(),static_cast<std::streamsize>(bytes.size()));out.close();
    fs::rename(tmp,path);
}
std::string read_file(const fs::path& path){
    const auto n=fs::file_size(path);
    if(n>static_cast<std::uintmax_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Checkpoint file exceeds supported size");
    std::ifstream in(path,std::ios::binary);
    if(!in)throw std::runtime_error("Cannot open checkpoint file");
    std::string result(static_cast<std::size_t>(n),'\0');
    if(n&&!in.read(result.data(),static_cast<std::streamsize>(n)))
        throw std::runtime_error("Truncated checkpoint file");
    if(in.peek()!=std::char_traits<char>::eof()||in.bad())
        throw std::runtime_error("Checkpoint file changed during read");
    return result;
}
std::string pack(const std::string& payload){
    std::ostringstream out;out.imbue(std::locale::classic());
    out<<"EONTEAMFILE 1 "<<payload.size()<<' '<<checksum(payload)<<'\n';
    out<<payload;return out.str();
}
std::string unpack(const std::string& bytes){
    const auto split=bytes.find('\n');
    if(split==std::string::npos)throw std::invalid_argument("Missing checkpoint file header");
    std::istringstream in(bytes.substr(0,split));in.imbue(std::locale::classic());
    std::string magic;int version=0;std::size_t n=0;std::uint64_t digest=0;
    if(!(in>>magic>>version>>n>>digest)||magic!="EONTEAMFILE"||version!=1||n!=bytes.size()-split-1)
        throw std::invalid_argument("Incompatible checkpoint file");
    in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing checkpoint header");
    auto payload=bytes.substr(split+1);
    if(checksum(payload)!=digest)throw std::invalid_argument("Checkpoint file checksum mismatch");
    return payload;
}
void assemble(Vec v){
    petsc_check(VecAssemblyBegin(v),"VecAssemblyBegin");
    petsc_check(VecAssemblyEnd(v),"VecAssemblyEnd");
}
Vector read(Vec v){
    PetscInt n=0;petsc_check(VecGetLocalSize(v,&n),"VecGetLocalSize");
    Vector x(static_cast<std::size_t>(n));const PetscScalar* p=nullptr;
    petsc_check(VecGetArrayRead(v,&p),"VecGetArrayRead");
    if(n)std::copy_n(p,x.size(),x.begin());
    petsc_check(VecRestoreArrayRead(v,&p),"VecRestoreArrayRead");
    return x;
}
void add(Vec v,const std::vector<std::size_t>& map,const Vector& value,InsertMode mode=ADD_VALUES){
    if(map.size()!=value.size())throw std::logic_error("Team port insertion shape");
    for(std::size_t i=0;i<map.size();++i)
        petsc_check(VecSetValue(v,petsc_index(map[i]),value[i],mode),"VecSetValue");
}
}
DomainTeam::DomainTeam(MPI_Comm world,int color):world_(world),color_(color){
    detail::require_petsc();
    if(world==MPI_COMM_NULL)throw std::invalid_argument("Null domain-team world");
    phase(world,[&]{if(color<0)throw std::invalid_argument("Invalid domain-team color");});
    int rank=0;mpi(MPI_Comm_rank(world,&rank));
    mpi(MPI_Comm_split(world,color,rank,&native_));
    try{
        mpi(MPI_Comm_rank(native_,&rank_));
        mpi(MPI_Comm_split(world,rank_==0?0:MPI_UNDEFINED,rank,&leaders_));
    }catch(...){MPI_Comm_free(&native_);throw;}
}
DomainTeam::~DomainTeam(){
    if(leaders_!=MPI_COMM_NULL)MPI_Comm_free(&leaders_);
    if(native_!=MPI_COMM_NULL)MPI_Comm_free(&native_);
}

struct TeamCoupler::Impl {
    const DomainTeam& team;
    std::unique_ptr<Model> model;
    std::size_t n;
    std::vector<std::size_t> map;
    Vector pressure;
    double time;
    // Only leaders allocate distributed vectors; no full interface vector.
    Vec residual=nullptr,magnitude=nullptr,slots=nullptr;
    IS from=nullptr,to=nullptr;VecScatter scatter=nullptr;
    Impl(const DomainTeam& t,std::unique_ptr<Model> m,std::size_t count,
         std::vector<std::size_t> ports,Vector p,double s):
        team(t),model(std::move(m)),n(count),map(std::move(ports)),pressure(std::move(p)),time(s){}
    ~Impl(){
        if(scatter)VecScatterDestroy(&scatter);
        if(from)ISDestroy(&from);if(to)ISDestroy(&to);
        if(slots)VecDestroy(&slots);if(magnitude)VecDestroy(&magnitude);
        if(residual)VecDestroy(&residual);
    }
    template<class F>void on_leaders(F&& f){
        phase(team.world(),[&]{if(team.leader())f();});
    }
    void initialize(){
        phase(team.world(),[&]{
            if(!n||!model||map.empty()||map.size()!=pressure.size()||model->port_count()!=map.size()||
               !std::isfinite(time)||time<0.||n>9007199254740991ULL)
                throw std::invalid_argument("Invalid team coupler topology");
            petsc_index(n);petsc_index(map.size());lin::finite_vector(pressure,"Nonfinite team pressure");
            for(auto j:map)if(j>=n)throw std::invalid_argument("Team junction out of range");
        });
        agree(team.world(),{double(n),time});
        phase(team.world(),[&]{
            Vector ids;for(auto j:map)ids.push_back(double(j));
            agree(team.native(),ids);agree(team.native(),pressure);
        });
        on_leaders([&]{
            const auto comm=team.leaders();
            petsc_check(VecCreateMPI(comm,PETSC_DECIDE,petsc_index(n),&residual),"VecCreateMPI");
            petsc_check(VecDuplicate(residual,&magnitude),"VecDuplicate");
            petsc_check(VecCreateSeq(PETSC_COMM_SELF,petsc_index(map.size()),&slots),"VecCreateSeq");
            std::vector<PetscInt> indices;for(auto j:map)indices.push_back(petsc_index(j));
            const auto count=petsc_index(indices.size());
            petsc_check(ISCreateGeneral(PETSC_COMM_SELF,count,indices.data(),PETSC_COPY_VALUES,&from),"ISCreateGeneral");
            petsc_check(ISCreateStride(PETSC_COMM_SELF,count,0,1,&to),"ISCreateStride");
            petsc_check(VecScatterCreate(residual,from,slots,to,&scatter),"VecScatterCreate");
            petsc_check(VecSet(magnitude,0.),"VecSet degree");
            phase(comm,[&]{add(magnitude,map,Vector(map.size(),1.));});
            assemble(magnitude);
            phase(comm,[&]{for(double d:read(magnitude))if(d<2.||!std::isfinite(d))
                throw std::invalid_argument("Every distributed team junction needs two ports");});
        });
        validate_pressures(pressure);
    }
    void validate_pressures(const Vector& p){
        phase(team.world(),[&]{
            if(p.size()!=map.size())throw std::invalid_argument("Checkpoint port pressure shape");
            lin::finite_vector(p,"Nonfinite team checkpoint pressure");
        });
        phase(team.world(),[&]{agree(team.native(),p);});
        on_leaders([&]{
            const auto comm=team.leaders();
            // Identical INSERT_VALUES are legal. Read back each mapped slot
            // to detect inconsistent shared junction pressures.
            petsc_check(VecSet(residual,0.),"VecSet pressure");
            phase(comm,[&]{add(residual,map,p,INSERT_VALUES);});
            assemble(residual);
            petsc_check(VecScatterBegin(scatter,residual,slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterBegin");
            petsc_check(VecScatterEnd(scatter,residual,slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterEnd");
            phase(comm,[&]{if(read(slots)!=p)
                throw std::invalid_argument("Pressure differs at a shared team junction");});
        });
    }
    struct Identity{int world_size=0,world_rank=0,native_size=0;};
    Identity identity()const{
        Identity id;
        mpi(MPI_Comm_size(team.world(),&id.world_size));
        mpi(MPI_Comm_rank(team.world(),&id.world_rank));
        mpi(MPI_Comm_size(team.native(),&id.native_size));
        return id;
    }
    fs::path directory(const fs::path& requested)const{
        fs::path path;
        phase(team.world(),[&]{
            if(requested.empty())throw std::invalid_argument("Empty team checkpoint generation");
            path=fs::absolute(requested).lexically_normal();
        });
        agree_string(team.world(),path.generic_string());return path;
    }
    std::string descriptor(){
        std::string payload,encoded;
        agree(team.world(),{time});
        validate_pressures(pressure);
        phase(team.world(),[&]{model->validate_checkpoint_time(time);payload=model->checkpoint();});
        phase(team.world(),[&]{agree_string(team.native(),payload);});
        phase(team.world(),[&]{
            const auto id=identity();
            std::ostringstream out;out.imbue(std::locale::classic());
            out<<std::setprecision(std::numeric_limits<double>::max_digits10)
               <<"EONTEAM 1 "<<id.world_size<<' '<<id.world_rank<<' '
               <<team.color()<<' '<<team.rank()<<' '<<id.native_size<<' '
               <<n<<' '<<time<<' '<<map.size()<<' ';
            for(std::size_t k=0;k<map.size();++k)out<<map[k]<<' '<<pressure[k]<<' ';
            out<<std::quoted(payload);
            if(!out)throw std::runtime_error("Cannot encode team checkpoint");
            encoded=pack(out.str());
        });
        return encoded;
    }
    void save_checkpoint(const fs::path& requested){
        const auto path=directory(requested);const auto id=identity();
        const auto bytes=descriptor();
        phase(team.world(),[&]{
            if(id.world_rank==0&&!fs::create_directory(path))
                throw std::invalid_argument("Team checkpoint generation already exists");
        });
        phase(team.world(),[&]{
            publish_file(path/("rank-"+std::to_string(id.world_rank)+".checkpoint"),bytes);
        });
        // All rank files are closed and published before the marker.
        phase(team.world(),[&]{
            if(id.world_rank==0){
                for(int r=0;r<id.world_size;++r)
                    if(!fs::is_regular_file(path/("rank-"+std::to_string(r)+".checkpoint")))
                        throw std::runtime_error("Missing rank checkpoint on shared filesystem");
                publish_file(path/"COMPLETE","EONTEAMGEN 1 "+std::to_string(id.world_size)+"\n");
            }
        });
    }
    void load_checkpoint(const fs::path& requested){
        const auto path=directory(requested);const auto id=identity();
        Vector p;double t=0.;std::string payload;
        // Every rank parses and validates its local envelope BEFORE any
        // native collective restore, preventing divergent control flow.
        phase(team.world(),[&]{
            if(read_file(path/"COMPLETE")!="EONTEAMGEN 1 "+std::to_string(id.world_size)+"\n")
                throw std::invalid_argument("Incomplete or incompatible team generation");
            const auto bytes=unpack(read_file(path/("rank-"+std::to_string(id.world_rank)+".checkpoint")));
            std::istringstream in(bytes);in.imbue(std::locale::classic());
            std::string magic;int version=0,ws=0,wr=-1,color=-1,nr=-1,ns=0;
            std::size_t junctions=0,ports=0;
            if(!(in>>magic>>version>>ws>>wr>>color>>nr>>ns>>junctions>>t>>ports)||
               magic!="EONTEAM"||version!=1||ws!=id.world_size||wr!=id.world_rank||
               color!=team.color()||nr!=team.rank()||ns!=id.native_size||
               junctions!=n||ports!=map.size()||!std::isfinite(t)||t<0.)
                throw std::invalid_argument("Incompatible team checkpoint topology, partition or clock");
            p.resize(ports);
            for(std::size_t k=0;k<ports;++k){
                std::size_t j=0;
                if(!(in>>j>>p[k])||j!=map[k]||!std::isfinite(p[k]))
                    throw std::invalid_argument("Team checkpoint port map or pressure mismatch");
            }
            if(!(in>>std::quoted(payload)))throw std::invalid_argument("Missing native model checkpoint");
            in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing team checkpoint bytes");
        });
        agree(team.world(),{t});
        validate_pressures(p);
        // Same native descriptor on the ranks of a given team is required;
        // native checkpoint APIs can themselves enter team collectives.
        phase(team.world(),[&]{agree_string(team.native(),payload);});
        std::unique_ptr<Model> candidate;
        phase(team.world(),[&]{
            candidate=model->clone();
            if(!candidate||candidate->port_count()!=map.size())
                throw std::logic_error("Team checkpoint clone shape mismatch");
        });
        phase(team.world(),[&]{candidate->restore_checkpoint(payload);});
        phase(team.world(),[&]{candidate->validate_checkpoint_time(t);});
        // This is the only mutation of the accepted physical state.
        model.swap(candidate);pressure.swap(p);time=t;
    }
    struct Balance{bool accepted=false;double max_flow=0.;};
    Balance balance(const Vector& v,double h,const TeamNewtonOptions& o){
        double value=0.;int accepted=0;
        on_leaders([&]{
            const auto comm=team.leaders();
            petsc_check(VecSet(residual,0.),"VecSet residual");
            petsc_check(VecSet(magnitude,0.),"VecSet magnitude");
            phase(comm,[&]{
                Vector q=v,a=v;
                for(std::size_t i=0;i<q.size();++i){q[i]/=h;a[i]=std::abs(q[i]);}
                lin::finite_vector(q,"Invalid team flow");add(residual,map,q);add(magnitude,map,a);
            });
            assemble(residual);assemble(magnitude);
            double local=0.;int pass=1;
            phase(comm,[&]{
                const auto r=read(residual),m=read(magnitude);
                for(std::size_t i=0;i<r.size();++i){
                    const double tol=o.abs_flow_tol+o.rel_flow_tol*m[i];
                    if(!std::isfinite(r[i])||!std::isfinite(tol))throw TrialFailure("Invalid global team residual");
                    local=std::max(local,std::abs(r[i]));if(std::abs(r[i])>tol)pass=0;
                }
            });
            mpi(MPI_Allreduce(&local,&value,1,MPI_DOUBLE,MPI_MAX,comm));
            mpi(MPI_Allreduce(&pass,&accepted,1,MPI_INT,MPI_MIN,comm));
        });
        // World rank zero is necessarily a team leader (split key is rank).
        mpi(MPI_Bcast(&value,1,MPI_DOUBLE,0,team.world()));
        mpi(MPI_Bcast(&accepted,1,MPI_INT,0,team.world()));
        return {accepted!=0,value};
    }
    struct Trial {std::unique_ptr<Model> candidate;Vector v;};
    PressureWaveform boundary(const Vector& p,const TeamNewtonOptions& o)const{
        return {o.waveform==Waveform::held?p:pressure,p,o.waveform};
    }
    // Team-local phases allow different numbers of FD columns in different
    // teams. The caller votes on world only after every team completes.
    Trial evaluate(const PressureWaveform& w,double h,std::size_t& count){
        Trial z;const auto comm=team.native();
        phase(comm,[&]{z.candidate=model->clone();if(!z.candidate||z.candidate->port_count()!=map.size())
            throw std::logic_error("Team model clone shape");});
        phase(comm,[&]{++count;z.v=z.candidate->advance_waveform(time,h,w);
            if(z.v.size()!=map.size())throw std::logic_error("Team trial volume shape");
            lin::finite_vector(z.v,"Nonfinite team trial volume");});
        agree(comm,z.v);return z;
    }
    Matrix jacobian(const Trial& e,const PressureWaveform& w,double h,const TeamNewtonOptions& o,std::size_t& count){
        Matrix jac;const auto comm=team.native();const auto m=map.size();
        phase(comm,[&]{
            if(o.analytic_jacobian){jac=model->volume_jacobian(time,h,w);
                if(jac.empty())jac=e.candidate->trial_volume_jacobian();}
        });
        // Agree on availability before selecting different control flow.
        agree(comm,{double(jac.size())});
        if(jac.empty()){
            jac.assign(m,Vector(m));
            for(std::size_t k=0;k<m;++k){
                const double dp=o.fd_relative_step*std::max(o.pressure_scale_pa,std::abs(w.end_pa[k]));
                bool ok=false;
                for(double sign:{1.,-1.}){
                    auto z=w;z.end_pa[k]+=sign*dp;
                    if(z.kind==Waveform::held)z.start_pa[k]=z.end_pa[k];
                    const double delta=z.end_pa[k]-w.end_pa[k];
                    if(!std::isfinite(delta)||delta==0.||!std::isfinite(z.end_pa[k]))continue;
                    try{
                        auto q=evaluate(z,h,count);
                        for(std::size_t l=0;l<m;++l)jac[l][k]=(q.v[l]-e.v[l])/delta;
                        ok=true;break;
                    }catch(const TrialFailure&){}
                }
                if(!ok)throw TrialFailure("Both native team FD directions failed");
            }
        }
        phase(comm,[&]{if(jac.size()!=m)throw std::logic_error("Team Jacobian shape");
            for(const auto& row:jac){if(row.size()!=m)throw std::logic_error("Team Jacobian row");
                lin::finite_vector(row,"Nonfinite team Jacobian");}});
        for(const auto& row:jac)agree(comm,row);
        return jac;
    }
    TeamStepReport step(double h,const TeamNewtonOptions& o){
        phase(team.world(),[&]{
            if(!positive(h)||!std::isfinite(time+h)||time+h<=time||
                !positive(o.abs_flow_tol)||!std::isfinite(o.rel_flow_tol)||o.rel_flow_tol<0.||
                !positive(o.pressure_scale_pa)||!positive(o.flow_scale_m3_s)||
                !positive(o.fd_relative_step)||o.fd_relative_step>=.1||
                !positive(o.linear_relative_tol)||o.linear_relative_tol>=1.||
                !o.max_iterations||!o.max_backtracks||!o.restart||!o.max_linear_iterations||
                (o.waveform!=Waveform::held&&o.waveform!=Waveform::linear))
                throw std::invalid_argument("Invalid team Newton controls");
            petsc_index(o.restart);petsc_index(o.max_linear_iterations);
            auto retained=o.schur_retained_junctions;
            std::sort(retained.begin(),retained.end());
            if(retained.size()>=n||std::adjacent_find(retained.begin(),retained.end())!=retained.end()||
                (!retained.empty()&&retained.back()>=n))throw std::invalid_argument("Invalid team retained junctions");
            if(o.max_iterations>9007199254740991ULL||o.max_backtracks>9007199254740991ULL)
                throw std::invalid_argument("Team Newton iteration limit overflow");
        });
        agree(team.world(),{h,time,o.abs_flow_tol,o.rel_flow_tol,o.pressure_scale_pa,o.flow_scale_m3_s,
            o.fd_relative_step,o.linear_relative_tol,double(o.max_iterations),double(o.max_backtracks),
            double(o.restart),double(o.max_linear_iterations),double(o.analytic_jacobian),double(o.waveform)});
        Vector retained_ids;for(auto j:o.schur_retained_junctions)retained_ids.push_back(double(j));
        agree(team.world(),retained_ids);
        const bool block=!retained_ids.empty();
        const double end=time+h;h=end-time;
        Vector p=pressure;Trial e;std::size_t trials=0,iterations=0,matvecs=0,pc_calls=0;
        phase(team.world(),[&]{e=evaluate(boundary(p,o),h,trials);});
        auto current=balance(e.v,h,o);
        for(std::size_t iter=0;;++iter){
            if(current.accepted){
                TeamStepReport report{time,end,current.max_flow,p,e.v,iter,trials,iterations,matvecs,pc_calls};
                model.swap(e.candidate);pressure.swap(p);time=end;return report;
            }
            if(iter>=o.max_iterations)throw TrialFailure("Team Newton iteration limit reached");
            Matrix J;
            phase(team.world(),[&]{J=jacobian(e,boundary(p,o),h,o,trials);});
            Vector dp(map.size());std::size_t its=0,calls=0,pc=0;
            on_leaders([&]{
                const auto m=map.size();
                std::vector<lin::DomainActions> actions;
                std::vector<std::vector<std::size_t>> maps;
                lin::DistributedReducedOptions opts;
                phase(team.leaders(),[&]{
                    lin::DomainBlock b;
                    b.volume=e.v;b.C.assign(m,Vector{});b.D=J;
                    opts.jacobi=!block;opts.relative_tol=o.linear_relative_tol;
                    if(block){opts.method=lin::ReducedKrylov::fgmres;opts.schur_retained_junctions=o.schur_retained_junctions;}
                    opts.absolute_tol_m3=.01*h*o.abs_flow_tol;opts.restart=o.restart;
                    if(!std::isfinite(opts.absolute_tol_m3))throw TrialFailure("Nonfinite team absolute tolerance");opts.max_iterations=o.max_linear_iterations;
                    for(std::size_t k=0;k<m;++k)for(std::size_t l=0;l<m;++l)
                        if(block)opts.approximate_contributions.push_back({map[k],map[l],J[k][l]});
                        else if(map[k]==map[l])opts.diagonal_contributions.push_back({map[k],J[k][l]});
                    actions.push_back(lin::make_dense_actions(std::move(b)));maps.push_back(map);
                });
                const auto result=lin::solve_distributed_reduced_petsc(team.leaders(),n,actions,maps,opts);
                dp=result.local_port_pressure_pa.at(0);its=result.iterations;calls=result.matvecs;pc=result.schur_pc_applications;
            });
            mpi(MPI_Bcast(dp.data(),static_cast<int>(dp.size()),MPI_DOUBLE,0,team.native()));
            unsigned long long counts[3]{static_cast<unsigned long long>(its),static_cast<unsigned long long>(calls),static_cast<unsigned long long>(pc)};
            mpi(MPI_Bcast(counts,3,MPI_UNSIGNED_LONG_LONG,0,team.world()));
            iterations+=counts[0];matvecs+=counts[1];pc_calls+=counts[2];
            bool accepted=false;double alpha=1.;
            for(std::size_t k=0;k<o.max_backtracks;++k,alpha*=.5){
                Vector next=p;for(std::size_t i=0;i<p.size();++i)next[i]+=alpha*dp[i];
                Trial z;
                try{
                    phase(team.world(),[&]{lin::finite_vector(next,"Nonfinite team Newton pressure");});
                    phase(team.world(),[&]{z=evaluate(boundary(next,o),h,trials);});
                    const auto b=balance(z.v,h,o);
                    if(b.accepted||b.max_flow<current.max_flow*(1.-1e-4*alpha)){
                        p.swap(next);e=std::move(z);current=b;accepted=true;break;
                    }
                }catch(const TrialFailure&){}
            }
            if(!accepted)throw TrialFailure("Team Newton line search failed");
        }
    }
};
TeamCoupler::TeamCoupler(const DomainTeam& t,std::unique_ptr<Model> m,std::size_t n,
    std::vector<std::size_t> map,Vector p,double time)
    :impl_(std::make_unique<Impl>(t,std::move(m),n,std::move(map),std::move(p),time)){impl_->initialize();}
TeamCoupler::~TeamCoupler()=default;
const Model& TeamCoupler::model()const noexcept{return *impl_->model;}
const Vector& TeamCoupler::local_pressure_pa()const noexcept{return impl_->pressure;}
double TeamCoupler::time_s()const noexcept{return impl_->time;}
TeamStepReport TeamCoupler::step(double h,const TeamNewtonOptions& o){return impl_->step(h,o);}
void TeamCoupler::save_checkpoint(const std::filesystem::path& path)const{impl_->save_checkpoint(path);}
void TeamCoupler::load_checkpoint(const std::filesystem::path& path){impl_->load_checkpoint(path);}
}
