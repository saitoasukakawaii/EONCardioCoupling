#include <eoncardiocoupling/eonsim_fsi_adapter.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <eonsim/fsi_domains.hpp>
#include <eonsim/checkpoint.hpp>
#include <petscsys.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <iterator>
#include <map>
#include <locale>
#include <sstream>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
void require(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}

// Compare directly assembled sparse and dense representations at one
// identical frozen candidate, including every structural zero.
void verify_sparse_fields(const EonSimFsiAdapter& model,double t,double h,const Vector& p,
    const eonsim::FsiExternalFieldEvaluation& dense,const fs::path& root){
    const auto before=model.checkpoint();
    const auto sparse=model.evaluate_fields(t,h,p,dense.state,false,true);
    require(sparse.A.empty()&&sparse.sparse_A&&sparse.state==dense.state&&
            sparse.field_kinds==dense.field_kinds&&sparse.residual==dense.residual&&
            sparse.inward_volume_m3==dense.inward_volume_m3&&sparse.B==dense.B&&
            sparse.C==dense.C&&sparse.D==dense.D,"native sparse/dense receipt parity");
    const auto& a=*sparse.sparse_A;const auto n=dense.state.size();
    require(a.row_offsets.size()==n+1&&a.row_offsets.back()==a.values.size()&&
            a.values.size()==a.column_indices.size()&&!a.values.empty()&&a.values.size()<n*n,
            "native sparse tangent must be genuinely sparse");
    for(std::size_t i=0;i<n;++i){
        std::size_t k=a.row_offsets[i];
        for(std::size_t j=0;j<n;++j){
            const double value=k<a.row_offsets[i+1]&&a.column_indices[k]==j?a.values[k++]:0.;
            require(value==dense.A[i][j],"native directly assembled CSR entry mismatch");
        }
        require(k==a.row_offsets[i+1],"native CSR row coverage");
    }
    auto actions=model.evaluate_sparse_field_actions(t,h,p,dense.state);
    require(!actions.actions.solve_A&&!actions.sparse_inverse_stats&&actions.state==dense.state&&
            actions.field_kinds==dense.field_kinds&&actions.actions.residual==dense.residual&&
            actions.actions.volume==dense.inward_volume_m3,"native sparse action receipt");
    Vector direction(n);for(std::size_t i=0;i<n;++i)direction[i]=std::sin(.37*(i+1));
    const auto av=actions.actions.A(direction);
    for(std::size_t i=0;i<n;++i){
        double expected=0.;for(std::size_t j=0;j<n;++j)expected+=dense.A[i][j]*direction[j];
        require(av[i]==expected,"native CSR exact A product mismatch");
    }
    // Use the same original native dense matrix as an independent factor
    // reference. The sparse inverse itself receives only directly assembled CSR.
    namespace li=linearization;
    auto inverse=model.evaluate_sparse_field_actions(t,h,p,dense.state,true);
    require(bool(inverse.actions.solve_A)&&inverse.actions.A(direction)==av,
            "sparse inverse changed exact internal action");
    const li::DenseFactor reference(dense.A);
    std::ofstream evidence(root/"external_sparse_inverse.csv",t==0.?std::ios::trunc:std::ios::app);
    if(t==0.)evidence<<"accepted_step,rhs,unknowns,nnz,rhs_norm,true_residual,limit,dense_error,dense_norm\n";
    evidence<<std::setprecision(17);
    require(bool(evidence),"sparse inverse evidence open");
    std::vector<Vector> rhs{av};
    for(std::size_t j=0;j<p.size();++j){
        Vector unit(p.size());unit[j]=1.;
        rhs.push_back(inverse.actions.B(unit));
    }
    rhs.emplace_back(n,0.);
    const auto copied=inverse.actions;
    // The actual native nested FieldSplit option is a separate local
    // iterative inverse, not a change to the MUMPS reference trajectory.
    auto split=model.evaluate_sparse_field_actions(t,h,p,dense.state,NativeFsiSparseInverse::native_fieldsplit);
    const auto partition=split.field_partition();
    li::validate_fsi_field_partition(partition,n);
    require(split.actions.A(direction)==av&&bool(split.actions.solve_A),"native FieldSplit exact action parity");
    std::ofstream split_evidence(root/"external_fieldsplit_inverse.csv",t==0.?std::ios::trunc:std::ios::app);
    if(t==0.)split_evidence<<"accepted_step,rhs,velocity_rows,pressure_rows,mesh_rows,structure_rows,nnz,rhs_norm,true_residual,limit,dense_error,dense_norm\n";
    split_evidence<<std::setprecision(17);require(bool(split_evidence),"native FieldSplit evidence open");
    // Raw, independently auditable coefficients and all solved vectors.
    // These are the same existing frozen receipts, not additional solves.
    const auto mode=t==0.?std::ios::trunc:std::ios::app;
    std::ofstream profile(root/"external_sparse_profile.csv",mode);
    if(t==0.)profile<<"accepted_step,solver,call,rhs,replay,unknowns,nnz,index_bytes,value_bytes,csr_payload_bytes,dense_payload_bytes,setups,solves,last_iterations,total_iterations,setup_seconds,solve_seconds,true_residual\n";
    profile<<std::setprecision(17);require(bool(profile),"native sparse profile open");
    const auto lu_initial=inverse.sparse_inverse_stats(),split_initial=split.sparse_inverse_stats();
    auto check_initial=[&](const NativeFsiSparseInverseStats& stats,NativeFsiSparseInverse policy){
        require(stats.policy==policy&&stats.unknowns==n&&stats.nnz==a.values.size()&&
                stats.csr_payload_bytes==(n+1+a.values.size())*sizeof(std::size_t)+a.values.size()*sizeof(double)&&
                stats.dense_payload_bytes==n*n*sizeof(double)&&stats.setups==0&&stats.solves==0&&
                stats.last_iterations==0&&stats.total_iterations==0&&stats.setup_seconds==0.&&
                stats.solve_seconds==0.&&stats.last_true_residual==0.,
                "exact action/stat read must not initialize sparse inverse");
    };
    check_initial(lu_initial,NativeFsiSparseInverse::petsc_lu);
    check_initial(split_initial,NativeFsiSparseInverse::native_fieldsplit);
    auto previous_lu=lu_initial,previous_split=split_initial;
    auto emit_profile=[&](const NativeFsiFieldActions& receipt,NativeFsiSparseInverseStats& previous,
                          const char* solver,std::size_t rhs_index,bool replay){
        const auto stats=receipt.sparse_inverse_stats();
        require(stats.policy==previous.policy&&stats.unknowns==previous.unknowns&&stats.nnz==previous.nnz&&
                stats.csr_payload_bytes==previous.csr_payload_bytes&&stats.dense_payload_bytes==previous.dense_payload_bytes&&
                stats.setups==1&&stats.solves==previous.solves+1&&
                stats.total_iterations==previous.total_iterations+stats.last_iterations&&
                std::isfinite(stats.setup_seconds)&&stats.setup_seconds>=0.&&
                (previous.setups==0||stats.setup_seconds==previous.setup_seconds)&&
                std::isfinite(stats.solve_seconds)&&stats.solve_seconds>=previous.solve_seconds&&
                std::isfinite(stats.last_true_residual)&&stats.last_true_residual>=0.,
                "sparse inverse must reuse one setup and account for each successful RHS");
        profile<<model.accepted_step()<<','<<solver<<','<<stats.solves<<','<<rhs_index<<','<<(replay?1:0)<<','
               <<stats.unknowns<<','<<stats.nnz<<','<<sizeof(std::size_t)<<','<<sizeof(double)<<','
               <<stats.csr_payload_bytes<<','<<stats.dense_payload_bytes<<','<<stats.setups<<','<<stats.solves<<','
               <<stats.last_iterations<<','<<stats.total_iterations<<','<<stats.setup_seconds<<','
               <<stats.solve_seconds<<','<<stats.last_true_residual<<'\n';
        previous=stats;
    };
    std::ofstream rows(root/"external_sparse_rows.csv",mode),
                  matrix(root/"external_sparse_matrix.csv",mode),
                  vectors(root/"external_sparse_vectors.csv",mode);
    if(t==0.){
        rows<<"accepted_step,row,field,b1,b7\n";
        matrix<<"accepted_step,row,column,value\n";
        vectors<<"accepted_step,rhs,row,b,dense,lu,fieldsplit\n";
    }
    rows<<std::setprecision(17);matrix<<std::setprecision(17);vectors<<std::setprecision(17);
    require(bool(rows)&&bool(matrix)&&bool(vectors)&&p.size()==2&&rhs.size()==4,
            "native sparse raw evidence scope");
    std::vector<std::string> names(n);
    for(std::size_t f=0;f<partition.size();++f)
        for(auto row:partition[f])names.at(row)=li::fsi_field_names[f];
    for(std::size_t i=0;i<n;++i){
        rows<<model.accepted_step()<<','<<i<<','<<names[i]<<','<<dense.B[i][0]<<','<<dense.B[i][1]<<'\n';
        for(std::size_t j=a.row_offsets[i];j<a.row_offsets[i+1];++j)
            matrix<<model.accepted_step()<<','<<i<<','<<a.column_indices[j]<<','<<a.values[j]<<'\n';
    }
    for(std::size_t k=0;k<rhs.size();++k){
        const auto answer=li::checked_internal_solve(inverse.actions,rhs[k]);
        emit_profile(inverse,previous_lu,"lu",k,false);
        const auto expected=reference.solve(rhs[k]);
        auto defect=actions.actions.A(answer);
        Vector difference(n);
        for(std::size_t i=0;i<n;++i){
            defect[i]-=rhs[k][i];difference[i]=answer[i]-expected[i];
        }
        const double rn=li::action_norm(rhs[k]),err=li::action_norm(defect);
        const double dn=li::action_norm(expected),delta=li::action_norm(difference);
        const double limit=inverse.actions.solve_absolute_tol+inverse.actions.solve_relative_tol*rn;
        require(err<=limit&&delta<=1e-8+1e-7*dn,"native sparse LU vs dense reference");
        if(k==0){
            const auto again=li::checked_internal_solve(copied,rhs[k]);
            emit_profile(inverse,previous_lu,"lu",k,true);
            Vector change(n);for(std::size_t i=0;i<n;++i)change[i]=again[i]-answer[i];
            require(li::action_norm(change)<=1e-12+1e-10*li::action_norm(answer),
                    "shared sparse factor must replay the same RHS");
        }
        evidence<<model.accepted_step()<<','<<k<<','<<n<<','<<a.values.size()<<','<<rn<<','
                <<err<<','<<limit<<','<<delta<<','<<dn<<'\n';
        const auto iterative=li::checked_internal_solve(split.actions,rhs[k]);
        emit_profile(split,previous_split,"fieldsplit",k,false);
        auto raw=actions.actions.A(iterative);Vector change(n);
        for(std::size_t i=0;i<n;++i){raw[i]-=rhs[k][i];change[i]=iterative[i]-expected[i];}
        const double sr=li::action_norm(raw),sd=li::action_norm(change);
        const double slimit=split.actions.solve_absolute_tol+split.actions.solve_relative_tol*rn;
        require(sr<=slimit&&sd<=1e-7+1e-6*dn,"native nested FieldSplit inverse vs dense reference");
        split_evidence<<model.accepted_step()<<','<<k;
        for(const auto& field:partition)split_evidence<<','<<field.size();
        split_evidence<<','<<a.values.size()<<','<<rn<<','<<sr<<','<<slimit<<','<<sd<<','<<dn<<'\n';
        for(std::size_t i=0;i<n;++i)
            vectors<<model.accepted_step()<<','<<k<<','<<i<<','<<rhs[k][i]<<','<<expected[i]<<','
                   <<answer[i]<<','<<iterative[i]<<'\n';
    }
    rows.close();matrix.close();vectors.close();
    require(bool(rows)&&bool(matrix)&&bool(vectors),"native sparse raw evidence write");
    split_evidence.close();require(bool(split_evidence),"native FieldSplit evidence write");
    bool refused=false;
    try{(void)copied.solve_A(Vector(n+1));}catch(const std::invalid_argument&){refused=true;}
    require(refused&&inverse.sparse_inverse_stats().solves==5&&split.sparse_inverse_stats().solves==4&&
            inverse.sparse_inverse_stats().setups==1&&split.sparse_inverse_stats().setups==1,
            "wrong RHS rejection must not alter setup or successful solve counts");
    profile.close();require(bool(profile),"native sparse profile write");
    evidence.close();require(bool(evidence),"sparse inverse evidence write");
    require(model.checkpoint()==before,"native sparse probe or inverse changed accepted checkpoint");
}

// Read-only checks on an already accepted generation. All intentional
// filesystem faults are confined to a private test workspace.
void verify_external_recovery(MPI_Comm comm,const std::shared_ptr<const eonsim::MeshPartition>& mesh,
    const eonsim::Config& cfg,const fs::path& root,const EonSimFsiAdapter& source,
    const Vector& endpoint,double next_h,const Vector& pressure){
    require(mesh->ranks==1&&source.accepted_step()==1,"external recovery fixture scope");
    const auto faults=root/"external-recovery";
    require(fs::create_directory(faults),"external recovery workspace must be new");
    std::ofstream report(root/"external_recovery.csv");
    report<<"case,rejected,accepted_unchanged,recovered\n";
    const auto record=[&](const char* name){
        report<<name<<",1,1,1\n";report.flush();
        require(bool(report),"external recovery evidence write");
    };
    const auto source_path=source.checkpoint_directory();
    const auto descriptor=source.checkpoint();
    const auto read_bytes=[](const fs::path& path){
        std::ifstream in(path,std::ios::binary);
        require(bool(in),"read immutable checkpoint bytes");
        std::string bytes((std::istreambuf_iterator<char>(in)),std::istreambuf_iterator<char>());
        require(!in.bad()&&!bytes.empty(),"read immutable checkpoint bytes");
        return bytes;
    };
    const auto original_manifest=read_bytes(source_path/"manifest");
    const auto original_rank=read_bytes(source_path/"state_rank0.h5");
    const auto signature=eonsim::fsi_external_checkpoint_signature(*mesh,cfg,std::vector<int>{1,7});
    const std::map<std::string,std::size_t> sizes{{"reduced",endpoint.size()},
        {"physical",10*mesh->nodes.size()},{"solid_displacement",3*mesh->nodes.size()},{"rigid",2}};
    const auto accepted=eonsim::read_checkpoint(source_path,*mesh,signature,sizes);
    require(accepted.fields.at("reduced")==endpoint,"external recovery source state");
    const auto original_relative=source_path.lexically_relative(root/"trials");
    const auto token=[](const fs::path& path){
        std::ostringstream out;out<<std::quoted(path.generic_string());return out.str();
    };
    const auto relocate=[&](const fs::path& relative){
        const auto from=token(original_relative);
        auto payload=descriptor;
        const auto pos=payload.find(from);
        require(pos!=std::string::npos&&payload.find(from,pos+from.size())==std::string::npos,
                "external recovery descriptor path");
        payload.replace(pos,from.size(),token(relative));return payload;
    };
    const auto copy_generation=[&](unsigned number){
        const auto relative=fs::path("trial-"+std::to_string(number))/"checkpoint"/source_path.filename();
        const auto dest=faults/relative;
        require(fs::create_directories(dest),"private copied generation");
        fs::copy_file(source_path/"manifest",dest/"manifest");
        fs::copy_file(source_path/"state_rank0.h5",dest/"state_rank0.h5");
        return relative;
    };
    const auto good=copy_generation(1000);
    EonSimFsiAdapter recovered(comm,mesh,cfg,std::vector<int>{1,7},faults);
    const auto good_payload=relocate(good);
    recovered.restore_checkpoint(good_payload);
    const auto assert_unchanged=[&]{
        require(recovered.checkpoint()==good_payload&&
                recovered.checkpoint_directory()==fs::canonical(faults/good)&&
                recovered.time_s()==source.time_s()&&recovered.accepted_step()==source.accepted_step()&&
                recovered.trial_volume_jacobian().empty(),"failed recovery changed accepted descriptor");
        require(source.checkpoint()==descriptor&&source.checkpoint_directory()==source_path&&
                read_bytes(source_path/"manifest")==original_manifest&&
                read_bytes(source_path/"state_rank0.h5")==original_rank&&
                read_bytes(faults/good/"manifest")==original_manifest&&
                read_bytes(faults/good/"state_rank0.h5")==original_rank,
                "fault damaged immutable accepted checkpoint bytes");
    };
    const auto reject_restore=[&](const std::string& payload,const char* expected,const char* name){
        bool refused=false;
        try{recovered.restore_checkpoint(payload);}
        catch(const std::exception& e){refused=std::string(e.what()).find(expected)!=std::string::npos;}
        require(refused,"expected specific external restore failure");
        assert_unchanged();
        recovered.restore_checkpoint(good_payload);
        assert_unchanged();record(name);
    };
    reject_restore(good_payload+" trailing","Trailing FSI checkpoint data","descriptor_trailing");
    reject_restore(relocate("../outside/checkpoint/generation_1"),
                   "Invalid native generation descriptor","descriptor_traversal");
    const auto missing=copy_generation(1001);
    require(fs::remove(faults/missing/"state_rank0.h5"),"remove copied rank shard");
    reject_restore(relocate(missing),"Missing checkpoint rank file","missing_rank");
    const auto malformed=copy_generation(1002);
    {
        std::ofstream out(faults/malformed/"manifest",std::ios::trunc);
        out<<"broken manifest\n";out.close();require(bool(out),"write copied bad manifest");
    }
    reject_restore(relocate(malformed),"Incomplete checkpoint","malformed_manifest");
    const auto corrupt=copy_generation(1003);
    {
        std::ofstream out(faults/corrupt/"state_rank0.h5",std::ios::binary|std::ios::trunc);
        out<<"not an HDF5 file\n";out.close();require(bool(out),"write copied bad HDF5");
    }
    reject_restore(relocate(corrupt),"Checkpoint HDF5 operation failed","corrupt_rank");
    const auto wrong_clock=copy_generation(1004);
    {
        std::ofstream out(faults/wrong_clock/"manifest",std::ios::trunc);
        out<<std::setprecision(17)<<"EONSim_checkpoint_v3 1 "<<accepted.step<<' '
           <<accepted.time+.001<<' '<<accepted.next_dt<<'\n';
        out.close();require(bool(out),"write copied mismatched clock");
    }
    reject_restore(relocate(wrong_clock),"Checkpoint clock/manifest mismatch","clock_mismatch");

    // The fresh private context will allocate trial-1 first. A plain file
    // there forces allocation to fail before native assembly or commit.
    {
        const auto blocked=faults/"trial-1";
        std::ofstream out(blocked);out<<"allocation fault\n";out.close();
        require(bool(out)&&fs::is_regular_file(blocked),"private allocation obstacle");
        bool refused=false;
        try{(void)recovered.accept_fields(source.time_s(),next_h,pressure,endpoint);}
        catch(const std::runtime_error& e){refused=std::string(e.what()).find("trial-1")!=std::string::npos;}
        require(refused,"candidate workspace allocation failure not exercised");
        assert_unchanged();
        require(fs::remove(blocked),"remove private allocation obstacle");
        recovered.restore_checkpoint(good_payload);
        require(recovered.evaluate_fields(source.time_s(),next_h,pressure).state==endpoint,
                "accepted field unavailable after allocation fault");
        assert_unchanged();record("workspace_allocation");
    }
    // Exercise the actual native HDF5 publication layer without rerunning
    // a solve. Rename of current.tmp onto a directory fails after rank
    // data and manifest are written. Retry only the publication operation.
    const auto publish_root=faults/"publication";
    require(fs::create_directories(publish_root/"current"),"private publication obstacle");
    bool failed=false;
    try{eonsim::write_checkpoint(comm,publish_root,*mesh,signature,accepted);}
    catch(const std::runtime_error& e){
        failed=std::string(e.what()).find("Checkpoint publication failed")!=std::string::npos;
    }
    require(failed&&fs::is_directory(publish_root/"current")&&
            fs::is_regular_file(publish_root/"current.tmp"),"native publication failure not exercised");
    assert_unchanged();
    require(fs::remove(publish_root/"current"),"remove publication obstacle");
    eonsim::write_checkpoint(comm,publish_root,*mesh,signature,accepted);
    require(fs::is_regular_file(publish_root/"current"),"native checkpoint retry did not publish");
    const auto replay=eonsim::read_checkpoint(publish_root,*mesh,signature,sizes);
    require(replay.step==accepted.step&&replay.time==accepted.time&&
            replay.next_dt==accepted.next_dt&&replay.fields==accepted.fields,
            "native publication retry changed accepted fields");
    assert_unchanged();record("native_publication");
    report.close();require(bool(report),"external recovery evidence close");
}
// Test-only predictor override: use the existing solved root, so this
// regression exercises global acceptance/rollback without another Newton solve.
class RootSeed final:public FullFieldModel{
    std::unique_ptr<Model> backend_;
    Vector root_;
    const FullFieldModel& full()const{return static_cast<const FullFieldModel&>(*backend_);}
public:
    RootSeed(std::unique_ptr<Model> backend,Vector root):backend_(std::move(backend)),root_(std::move(root)){}
    std::size_t port_count()const noexcept override{return backend_->port_count();}
    bool supports_parallel_trials()const noexcept override{return false;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<RootSeed>(backend_->clone(),root_);}
    Vector advance(double,double,const Vector&)override{throw std::logic_error("unexpected condensed solve");}
    FullFieldInitial field_initial(double t,double h)const override{
        auto a=full().field_initial(t,h);
        require(a.state.size()==root_.size(),"native bridge predictor shape");a.state=root_;return a;
    }
    linearization::DomainActions field_linearization(double t,double h,const Vector& x,const PressureWaveform& w)const override{
        return full().field_linearization(t,h,x,w);
    }
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform& w)override{
        return static_cast<FullFieldModel&>(*backend_).accept_field(t,h,x,w);
    }
    std::string checkpoint()const override{return backend_->checkpoint();}
    void restore_checkpoint(const std::string& s)override{backend_->restore_checkpoint(s);}
    void validate_checkpoint_time(double t)const override{backend_->validate_checkpoint_time(t);}
};
class FixedExchangePeer final:public FullFieldModel{
    Vector v_;
    bool fail_;
    double time_=0.;
public:
    FixedExchangePeer(Vector v,bool fail):v_(std::move(v)),fail_(fail){}
    std::size_t port_count()const noexcept override{return v_.size();}
    std::unique_ptr<Model> clone()const override{return std::make_unique<FixedExchangePeer>(*this);}
    Vector advance(double,double,const Vector&)override{throw std::logic_error("unexpected condensed solve");}
    FullFieldInitial field_initial(double t,double)const override{validate_checkpoint_time(t);return {};}
    linearization::DomainActions field_linearization(double t,double,const Vector& x,const PressureWaveform& w)const override{
        validate_checkpoint_time(t);
        require(x.empty()&&w.kind==Waveform::held&&w.end_pa.size()==v_.size(),"peer contract");
        return linearization::make_dense_full_field_actions(
            {{},v_,{},{},Matrix(v_.size()),Matrix(v_.size(),Vector(v_.size()))});
    }
    Vector accept_field(double t,double h,const Vector&,const PressureWaveform&)override{
        validate_checkpoint_time(t);
        if(fail_)throw TrialFailure("Injected later-domain acceptance failure");
        time_=t+h;return v_;
    }
    std::string checkpoint()const override{
        std::ostringstream s;s<<std::setprecision(17)<<time_;return s.str();
    }
    void validate_checkpoint_time(double t)const override{if(t!=time_)throw std::invalid_argument("peer clock");}
};

void verify_full_field_rollback(const EonSimFsiAdapter& predecessor,const Vector& endpoint,
    const Vector& pressure,const Vector& trial_volume,double h,const fs::path& root){
    require(predecessor.time_s()==0.&&pressure.size()==2&&trial_volume.size()==2,"full-field rollback fixture");
    const NativeFsiFieldScales scales{{1.,1.},{1.,.01},{1.,.01},{1.,1.}};
    const auto saved=predecessor.checkpoint();
    EonSimFsiFullFieldAdapter bridge(predecessor,scales);
    const auto initial=bridge.field_initial(0.,h);
    require(initial.state.size()==endpoint.size()&&!bridge.supports_parallel_trials()&&
            bridge.checkpoint()==saved,"native full-field predictor contract");
    const PressureWaveform held{pressure,pressure,Waveform::held};
    auto linear=held;linear.kind=Waveform::linear;
    bool refused=false;
    try{(void)bridge.field_linearization(0.,h,endpoint,linear);}
    catch(const std::invalid_argument&){refused=true;}
    require(refused,"native bridge must reject a ramp");
    refused=false;
    try{(void)bridge.advance(0.,h,pressure);}
    catch(const std::logic_error&){refused=true;}
    require(refused,"native bridge must reject condensed advance");
    refused=false;
    try{(void)bridge.accepted_error_state();}
    catch(const std::invalid_argument&){refused=true;}
    require(refused,"unqualified native adaptive state must fail closed");
    auto opposite=trial_volume;for(auto& v:opposite)v=-v;
    const auto make=[&](bool fail){
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(std::make_unique<RootSeed>(bridge.clone(),endpoint));
        m.push_back(std::make_unique<FixedExchangePeer>(opposite,fail));
        return FullFieldCoupler(std::move(m),{{"port1",{{0,0},{1,0}},pressure[0]},
                                              {"port7",{{0,1},{1,1}},pressure[1]}});
    };
    const auto count=[&]{
        std::size_t n=0;
        for(const auto& e:fs::directory_iterator(root/"trials"))
            if(fs::is_regular_file(e.path()/"checkpoint"/"current"))++n;
        return n;
    };
    const auto checkpoint=[](const FullFieldCoupler& c){
        std::ostringstream s;c.save_checkpoint(s);return s.str();
    };
    FullFieldOptions o;o.pressure_scale_pa=1.;o.flow_scale_m3_s=.01;
    o.internal_tol=1e-9;o.abs_flow_tol=1e-10;o.rel_flow_tol=1e-8;
    auto failed=make(true);
    const auto before=checkpoint(failed);
    const auto generations=count();
    refused=false;
    try{(void)failed.step(h,o);}
    catch(const TrialFailure& e){refused=std::string(e.what())=="Injected later-domain acceptance failure";}
    require(refused&&count()==generations+1,"FSI clone acceptance before peer failure was not exercised");
    require(failed.time_s()==0.&&failed.pressure_pa()==pressure&&checkpoint(failed)==before&&
            predecessor.checkpoint()==saved&&bridge.checkpoint()==saved,
            "later domain failure changed accepted global state");
    failed.model(0).validate_checkpoint_time(0.);
    failed.model(1).validate_checkpoint_time(0.);
    // A new valid transaction from the identical accepted state succeeds.
    auto good=make(false);
    const auto r=good.step(h,o);
    require(r.newton_iterations==0&&good.time_s()==h&&r.pressure_pa==pressure&&
            r.field_state[0]==endpoint&&count()==generations+2,
            "root-seeded global acceptance did not publish");
    for(std::size_t i=0;i<pressure.size();++i)
        require(std::abs(r.inward_volume_m3[0][i]-trial_volume[i])<=1e-16+1e-10*std::abs(trial_volume[i])&&
                std::abs(r.junction_volume_residual_m3[i])<=h*o.abs_flow_tol+
                   o.rel_flow_tol*2.*std::abs(trial_volume[i]),"accepted full-field exchange mismatch");
    require(checkpoint(failed)==before&&predecessor.checkpoint()==saved,
            "successful independent transaction changed rejected/original history");
    std::ofstream out(root/"external_full_field_rollback.csv");
    out<<"case,accepted_state_unchanged,isolated_generations,accepted\n"
       <<"later_domain_reject,1,1,0\n"
       <<"subsequent_valid_transaction,1,1,1\n";
    out.close();require(bool(out),"full-field rollback receipt write");
}
// Independent algebraic held-pressure resistor, matching the existing
// condensed Resistor fixture but exposing exact full-field actions.
// No internal solve or reference endpoint is used as a predictor.
class HeldResistorField final:public FullFieldModel{
    double resistance_,reservoir_,time_=0.,inventory_=0.;
    void validate(double t,double h,const Vector& x,const PressureWaveform& w)const{
        validate_checkpoint_time(t);
        if(!std::isfinite(h)||h<=0.||!std::isfinite(t+h)||t+h<=t||
           !x.empty()||w.kind!=Waveform::held||w.start_pa!=w.end_pa||
           w.end_pa.size()!=1||!std::isfinite(w.end_pa[0]))
            throw std::invalid_argument("Held resistor full-field command");
    }
public:
    HeldResistorField(double r,double p):resistance_(r),reservoir_(p){
        if(!std::isfinite(r)||r<=0.||!std::isfinite(p))
            throw std::invalid_argument("Held resistor configuration");
    }
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<HeldResistorField>(*this);}
    Vector advance(double,double,const Vector&)override{throw std::logic_error("unexpected condensed resistor solve");}
    FullFieldInitial field_initial(double t,double)const override{validate_checkpoint_time(t);return {};}
    linearization::DomainActions field_linearization(double t,double h,const Vector& x,const PressureWaveform& w)const override{
        validate(t,h,x,w);
        const double v=h*((w.end_pa[0]-reservoir_)/resistance_);
        return linearization::make_dense_full_field_actions({{},{v},{},{},{{}},{{h/resistance_}}});
    }
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform& w)override{
        auto a=field_linearization(t,h,x,w);
        const double next=inventory_+a.volume[0];
        if(!std::isfinite(next))throw TrialFailure("nonfinite held resistor inventory");
        inventory_=next;time_=t+h;return a.volume;
    }
    std::string checkpoint()const override{
        std::ostringstream s;s.imbue(std::locale::classic());
        s<<std::setprecision(std::numeric_limits<double>::max_digits10)
         <<"HELD-R 1 "<<resistance_<<' '<<reservoir_<<' '<<time_<<' '<<inventory_;
        return s.str();
    }
    void restore_checkpoint(const std::string& payload)override{
        std::istringstream s(payload);s.imbue(std::locale::classic());
        std::string magic;int version=0;double r=0.,p=0.,t=0.,v=0.;
        if(!(s>>magic>>version>>r>>p>>t>>v)||magic!="HELD-R"||version!=1||
           r!=resistance_||p!=reservoir_||!std::isfinite(t)||t<0.||!std::isfinite(v))
            throw std::invalid_argument("Invalid held resistor checkpoint");
        s>>std::ws;if(!s.eof())throw std::invalid_argument("Trailing held resistor checkpoint data");
        time_=t;inventory_=v;
    }
    void validate_checkpoint_time(double t)const override{
        if(t!=time_)throw std::invalid_argument("Held resistor clock");
    }
    double inventory()const noexcept{return inventory_;}
};

void verify_full_field_newton(const EonSimFsiAdapter& cold,const Coupler& condensed,
    const StepReport& reference,const fs::path& root){
    constexpr double h=.004;
    const Vector p0{.2,.1};
    require(cold.time_s()==0.&&reference.start_s==0.&&reference.end_s==h&&
            condensed.time_s()==h,"full-field nonlinear fixture clock");
    const NativeFsiFieldScales scales{{1.,1.},{1.,.01},{1.,.01},{1.,1.}};
    const auto before=cold.checkpoint();
    const auto& condensed_native=dynamic_cast<const EonSimFsiAdapter&>(condensed.model(0));
    const auto reference_descriptor=condensed_native.checkpoint();
    const auto make=[&]{
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(std::make_unique<EonSimFsiFullFieldAdapter>(cold,scales));
        m.push_back(std::make_unique<HeldResistorField>(100.,p0[0]));
        m.push_back(std::make_unique<HeldResistorField>(100.,p0[1]));
        return FullFieldCoupler(std::move(m),{{"p1",{{0,0},{1,0}},p0[0]},
                                             {"p7",{{0,1},{2,0}},p0[1]}});
    };
    const auto count=[&]{
        std::size_t n=0;
        for(const auto& e:fs::directory_iterator(root/"trials"))
            if(fs::is_regular_file(e.path()/"checkpoint"/"current"))++n;
        return n;
    };
    auto full=make();
    const auto& initial_backend=dynamic_cast<const EonSimFsiFullFieldAdapter&>(full.model(0));
    const auto initial=initial_backend.field_initial(0.,h);
    const auto generations=count();
    FullFieldOptions o;
    o.pressure_scale_pa=1.;o.flow_scale_m3_s=.01;
    // More restrictive than the native fixture absolute field gate; the
    // native acceptance independently reassembles each residual group.
    o.internal_tol=5e-13;o.abs_flow_tol=1e-10;o.rel_flow_tol=1e-8;
    o.linear.dense_limit=2050; // bounded native 2048 plus two pressure unknowns
    o.linear.absolute_tol=1e-14;
    const auto report=full.step(h,o);
    require(report.newton_iterations>0&&report.linear_iterations>0&&report.matvecs>0&&
            report.evaluations>=report.newton_iterations+1&&report.pc_applications==0&&
            report.linear_true_residuals.size()==report.newton_iterations&&
            report.max_scaled_internal_residual<=o.internal_tol,
            "nonlinear full-field solve was not exercised");
    require(full.time_s()==h&&report.field_state.size()==3&&
            report.field_state[0].size()==initial.state.size()&&
            report.field_state[1].empty()&&report.field_state[2].empty()&&
            report.field_state[0]!=initial.state,
            "full-field state must advance from native predictor");
    require(count()==generations+1,"full-field probes must not publish native generations");
    const auto& committed=dynamic_cast<const EonSimFsiFullFieldAdapter&>(full.model(0)).native();
    require(committed.accepted_step()==1&&committed.time_s()==h&&
            committed.trial_volume_jacobian().empty()&&committed.trial_tangent_action_calls()==0&&
            committed.trial_tangent_pc_calls()==0&&committed.trial_tangent_iterations()==0,
            "full-field acceptance unexpectedly returned condensed tangent evidence");
    // Reuse the already executed condensed ring as an independent solution
    // reference. These post-acceptance probes are read-only; neither solves.
    const auto ref_state=condensed_native.evaluate_fields(h,h,reference.pressure_pa).state;
    const auto actual=committed.evaluate_fields(h,h,report.pressure_pa).state;
    require(actual==report.field_state[0]&&actual.size()==ref_state.size(),"accepted reduced field parity");
    double field_error=0.,field_move=0.;
    for(std::size_t i=0;i<actual.size();++i){
        const double scale=initial.variable_scale.at(i);
        field_error=std::max(field_error,std::abs(actual[i]-ref_state[i])/scale);
        field_move=std::max(field_move,std::abs(actual[i]-initial.state[i])/scale);
        require(std::abs(actual[i]-ref_state[i])<=scale*2e-6+1e-5*std::abs(ref_state[i]),
                "full/condensed physical field mismatch");
    }
    require(field_move>1e-10,"nontrivial native field update missing");
    std::ofstream out(root/"external_full_field_newton.csv");
    out<<std::setprecision(17)
       <<"tag,dt_s,initial_pressure_pa,full_pressure_pa,reference_pressure_pa,"
         "full_fsi_in_m3,reference_fsi_in_m3,full_peer_in_m3,reference_peer_in_m3,"
         "full_junction_residual_m3,full_newton_iterations,full_evaluations,"
         "full_matvecs,max_scaled_internal_residual,max_scaled_field_error,max_scaled_field_update\n";
    require(report.pressure_pa.size()==2&&reference.pressure_pa.size()==2&&
            report.inward_volume_m3.size()==3&&reference.inward_volume_m3.size()==3,
            "nonlinear full-field receipt shape");
    for(std::size_t i=0;i<2;++i){
        const auto& peer=dynamic_cast<const HeldResistorField&>(full.model(i+1));
        const double vf=report.inward_volume_m3[0].at(i),vr=reference.inward_volume_m3[0].at(i);
        const double vp=report.inward_volume_m3[i+1].at(0),vpr=reference.inward_volume_m3[i+1].at(0);
        require(std::abs(report.pressure_pa[i]-reference.pressure_pa[i])<1e-6&&
                std::abs(vf-vr)<1e-11&&std::abs(vp-vpr)<1e-11,
                "full/condensed junction pressure or exchange mismatch");
        require(vp==h*((report.pressure_pa[i]-p0[i])/100.)&&peer.inventory()==vp&&
                std::abs(vf+vp)<=h*o.abs_flow_tol+o.rel_flow_tol*(std::abs(vf)+std::abs(vp))&&
                report.junction_volume_residual_m3[i]==vf+vp,
                "independent held resistor or committed junction ledger mismatch");
        out<<(i==0?1:7)<<','<<h<<','<<p0[i]<<','<<report.pressure_pa[i]<<','<<reference.pressure_pa[i]
           <<','<<vf<<','<<vr<<','<<vp<<','<<vpr<<','<<report.junction_volume_residual_m3[i]
           <<','<<report.newton_iterations<<','<<report.evaluations<<','<<report.matvecs
           <<','<<report.max_scaled_internal_residual<<','<<field_error<<','<<field_move<<'\n';
    }
    out.close();require(bool(out),"full-field nonlinear evidence write");
    std::ostringstream saved;full.save_checkpoint(saved);
    auto replay=make();std::istringstream input(saved.str());replay.load_checkpoint(input);
    std::ostringstream roundtrip;replay.save_checkpoint(roundtrip);
    require(roundtrip.str()==saved.str()&&replay.time_s()==h&&replay.pressure_pa()==report.pressure_pa&&
            dynamic_cast<const EonSimFsiFullFieldAdapter&>(replay.model(0)).native().
                evaluate_fields(h,h,report.pressure_pa).state==actual,
            "nonlinear full-field accepted checkpoint did not restore");
    require(count()==generations+1&&cold.checkpoint()==before&&
            condensed_native.checkpoint()==reference_descriptor,
            "full-field solve or restart changed reference accepted history");
}
int main(int argc,char** argv){
    if(argc<3)return 2;
    const std::string mode=argc>=4?argv[3]:"be";
    if(mode!="be"&&mode!="bdf2"&&mode!="alpha"&&mode!="matrixfree"&&mode!="blockpc")return 2;
    const bool matrixfree=mode=="matrixfree"||mode=="blockpc";
    const auto file=fs::absolute(argv[1]),root=fs::absolute(argv[2]);
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 2;
    MPI_Comm comm=PETSC_COMM_WORLD;int rank=0,size=0,status=0;
    MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
    try{
        auto cfg=eonsim::read_config(file);
        if(mode=="bdf2")cfg.time_integration.scheme=eonsim::TimeScheme::bdf2;
        if(mode=="alpha"){cfg.time_integration.scheme=eonsim::TimeScheme::generalized_alpha;cfg.time_integration.rho_infinity=.5;}
        if(matrixfree){
            require(!PetscOptionsSetValue(nullptr,"-fsi_matrix_free","true"),"matrix-free flag");
            require(!PetscOptionsSetValue(nullptr,"-fsi_reduced_pc","true"),"reduced PC flag");
        }
        auto exact_cfg=cfg;
        exact_cfg.fsi.external_exact_port_tangent=true;
        exact_cfg.fsi.external_tangent_block_pc=mode=="blockpc";
        int ready=1;
        if(rank==0)try{
            fs::create_directories(root);
            auto mesh=eonsim::read_fsi_domains(cfg.mesh,cfg.fsi.domains);
            eonsim::prepare_partitions(mesh,size,root/"partition");
        }catch(const std::exception& e){std::cerr<<e.what()<<'\n';ready=0;}
        MPI_Bcast(&ready,1,MPI_INT,0,comm);require(ready,"partition failed");
        auto mesh=std::make_shared<const eonsim::MeshPartition>(eonsim::read_partition(root/"partition",rank,size));
        auto make=[&](bool tangent){return std::make_unique<EonSimFsiAdapter>(comm,mesh,
            tangent?exact_cfg:cfg,std::vector<int>{1,7},root/"trials");};
        auto a=make(true),reference=make(false);
        std::unique_ptr<EonSimFsiAdapter> external;
        if(mode=="be"&&size==1)external=make(true);
        if(mode=="be"&&size==1){
            const auto before=reference->checkpoint();
            const Vector p{.2,.1};const double h=.004;
            auto e=reference->evaluate_fields(0.,h,p);
            require(!e.convergence,"default field probe must not run convergence gate");
            const auto predictor=reference->evaluate_fields(0.,h,p,e.state,true);
            require(predictor.convergence&&!predictor.convergence->passed,
                    "loaded initial predictor must not pass native convergence");
            for(const auto& field:predictor.convergence->fields){
                require(field.rms==field.initial_rms&&
                        field.limit==field.tolerance.absolute_tolerance+
                            field.tolerance.relative_tolerance*field.initial_rms,
                        "native field acceptance baseline");
            }
            const auto n=e.state.size();
            require(n>0&&e.A.size()==n&&e.B.size()==n&&e.C.size()==2&&e.D.size()==2&&
                    e.field_kinds.size()==n,"native arbitrary field probe shape");
            using Kind=eonsim::FsiExternalFieldKind;
            // Distinct reference magnitudes are test values, not recommended SI defaults.
            const NativeFsiFieldScales scales{{2.,3.},{5.,7.},{11.,13.},{17.,19.}};
            NativeFsiFieldActions synthetic;
            synthetic.state={0.,1.,2.,3.};
            synthetic.field_kinds={Kind::solid_velocity,Kind::fluid_pressure,
                                   Kind::mesh_displacement,Kind::fluid_velocity};
            const auto mapped=synthetic.scaled_initial(scales);
            require(mapped.state==synthetic.state&&mapped.variable_scale==Vector{17.,5.,11.,2.}&&
                    mapped.residual_scale==Vector{19.,7.,13.,3.},"semantic scale mapping");
            auto invalid_scales=scales;invalid_scales.mesh_displacement.residual=0.;
            bool scale_refused=false;
            try{(void)synthetic.scaled_initial(invalid_scales);}
            catch(const std::invalid_argument&){scale_refused=true;}
            require(scale_refused,"zero native residual scale must fail closed");
            invalid_scales=scales;invalid_scales.fluid_pressure.variable=std::numeric_limits<double>::quiet_NaN();
            scale_refused=false;
            try{(void)synthetic.scaled_initial(invalid_scales);}
            catch(const std::invalid_argument&){scale_refused=true;}
            require(scale_refused,"nonfinite native variable scale must fail closed");
            synthetic.field_kinds.pop_back();scale_refused=false;
            try{(void)synthetic.scaled_initial(scales);}
            catch(const std::invalid_argument&){scale_refused=true;}
            require(scale_refused,"native scale layout mismatch must fail closed");
            const auto frozen=reference->evaluate_field_actions(0.,h,p,e.state);
            const auto initial=frozen.scaled_initial(scales);
            require(frozen.field_kinds==e.field_kinds&&initial.state==e.state&&
                    initial.variable_scale.size()==n&&initial.residual_scale.size()==n,
                    "native semantic scale receipt");
            for(std::size_t i=0;i<n;++i){
                const auto kind=e.field_kinds[i];
                const auto expected=kind==Kind::fluid_velocity?scales.fluid_velocity:
                    kind==Kind::fluid_pressure?scales.fluid_pressure:
                    kind==Kind::mesh_displacement?scales.mesh_displacement:scales.solid_velocity;
                require(initial.variable_scale[i]==expected.variable&&initial.residual_scale[i]==expected.residual,
                        "native independent row/column scale ordering");
            }
            auto rejects_probe=[&](double t,double dt,const Vector& pressure,const Vector& state){
                bool refused=false;
                try{(void)reference->evaluate_fields(t,dt,pressure,state);}
                catch(const std::invalid_argument&){refused=true;}
                require(refused,"invalid native field command must fail closed");
                require(reference->checkpoint()==before,"invalid probe changed accepted history");
            };
            const auto nan=std::numeric_limits<double>::quiet_NaN();
            rejects_probe(0.,0.,p,{});
            rejects_probe(0.,h,Vector{nan,.1},{});
            rejects_probe(0.,h,Vector{.2},{});
            rejects_probe(0.,h,p,Vector(2049,0.));
            auto invalid=e.state;invalid.front()=nan;
            rejects_probe(0.,h,p,invalid);
            auto x=e.state;Vector d(n);
            for(std::size_t j=0;j<n;++j){d[j]=std::sin(.37*(j+1));x[j]+=1e-6*d[j];}
            e=reference->evaluate_fields(0.,h,p,x);
            verify_sparse_fields(*reference,0.,h,p,e,root);
            auto lo=x,hi=x;constexpr double eps=1e-7;
            for(std::size_t j=0;j<n;++j){lo[j]-=eps*d[j];hi[j]+=eps*d[j];}
            const auto l=reference->evaluate_fields(0.,h,p,lo),u=reference->evaluate_fields(0.,h,p,hi);
            double err=0.,scale=0.;
            for(std::size_t i=0;i<n;++i){
                double action=0.;for(std::size_t j=0;j<n;++j)action+=e.A[i][j]*d[j];
                const double fd=(u.residual[i]-l.residual[i])/(2*eps);
                err=std::max(err,std::abs(action-fd));scale=std::max(scale,std::abs(fd));
            }
            require(err<=1e-7+2e-4*scale,"native field A action versus centered residual");
            for(std::size_t i=0;i<2;++i){
                double action=0.;for(std::size_t j=0;j<n;++j)action+=e.C[i][j]*d[j];
                const double fd=(u.inward_volume_m3[i]-l.inward_volume_m3[i])/(2*eps);
                require(std::abs(action-fd)<=1e-10+2e-5*std::abs(fd),"native C versus centered volume");
            }
            for(std::size_t j=0;j<2;++j){
                auto p0=p,p1=p;p0[j]-=1e-3;p1[j]+=1e-3;
                const auto a0=reference->evaluate_fields(0.,h,p0,x),a1=reference->evaluate_fields(0.,h,p1,x);
                for(std::size_t i=0;i<n;++i){
                    const double fd=(a1.residual[i]-a0.residual[i])/.002;
                    require(std::abs(fd-e.B[i][j])<=1e-8+2e-5*std::abs(fd),"native B versus centered load");
                }
                require(a0.inward_volume_m3==a1.inward_volume_m3,"native D at fixed field");
            }
            require(reference->checkpoint()==before&&!fs::exists(root/"trials"/"full-field-probe-never-write")&&
                !fs::exists(root/"trials"/"full-field-probe-never-write.vtu"),"probe must not publish state");
        }
        std::ofstream external_ledger,external_fields;
        if(external&&rank==0){
            // Export the partition as stored, not numerical geometry results.
            // Only the pinned conformal two-port BE fixture is audited here.
            require(mesh->rank==0&&mesh->ranks==1&&mesh->owned_nodes==mesh->nodes.size()&&
                    !mesh->reference_projection&&cfg.fsi.domains.fluid_region==10&&
                    cfg.fsi.domains.solid_region==20,"external geometry fixture scope");
            // Export the actual material/time-stabilization settings. The
            // independent energy oracle below is deliberately restricted to
            // the pinned linear-solid fixture, with no additional wall loads.
            const auto& f=cfg.fsi;
            require(f.solid_law==eonsim::SolidLaw::linear&&!f.regular_tet_stabilization&&
                    !f.stabilization_time_scale&&f.backflow_stabilization==0.&&
                    !f.inlet&&!f.inlet_flow&&!f.pressure_time&&f.domains.wall_supports.empty()&&
                    f.domains.rcr_outlets.empty(),"external energy fixture scope");
            std::ofstream material(root/"external_material.csv");
            material<<std::setprecision(17)
                <<"fluid_density,fluid_viscosity,solid_density,young,poisson,grad_div_viscosity,fixed_tau\n"
                <<f.density<<','<<f.viscosity<<','<<f.solid_density<<','<<f.young<<','
                <<f.poisson<<','<<f.grad_div_viscosity<<','<<f.stabilization_tau.value_or(-1.)<<'\n';
            material.close();require(bool(material),"raw energy material write");
            std::ofstream nodes(root/"external_nodes.csv"),cells(root/"external_cells.csv"),
                          faces(root/"external_faces.csv");
            nodes<<std::setprecision(17)<<"node,x,y,z\n";
            cells<<"cell,tag,n0,n1,n2,n3\n";
            faces<<"face,tag,n0,n1,n2\n";
            for(std::size_t i=0;i<mesh->nodes.size();++i){
                const auto& p=mesh->nodes[i].position;
                nodes<<i<<','<<p[0]<<','<<p[1]<<','<<p[2]<<'\n';
            }
            for(std::size_t i=0;i<mesh->cells.size();++i){
                const auto& cell=mesh->cells[i];
                cells<<i<<','<<cell.physical_tag;
                for(auto n:cell.nodes)cells<<','<<n;
                cells<<'\n';
            }
            for(std::size_t i=0;i<mesh->boundary.size();++i){
                const auto& face=mesh->boundary[i];
                faces<<i<<','<<face.physical_tag;
                for(auto n:face.nodes)faces<<','<<n;
                faces<<'\n';
            }
            nodes.close();cells.close();faces.close();
            require(bool(nodes)&&bool(cells)&&bool(faces),"raw external geometry write");
            external_fields.open(root/"external_fields.csv");
            external_fields<<std::setprecision(17)
                <<"source,step,node,ux,uy,uz,p,dmx,dmy,dmz,vsx,vsy,vsz,dsx,dsy,dsz\n";
            require(bool(external_fields),"raw external fields open");
            external_ledger.open(root/"external_ledger.csv");
            require(bool(external_ledger),"external ledger open");
            external_ledger<<std::setprecision(17)
                <<"source,step,tag,t0_s,t1_s,dt_s,pressure_pa,area_m2,outward_q_m3_s,outward_volume_m3,outward_work_j,"
                  "volume_before_m3,volume_after_m3,returned_inward_m3\n";
        }
        std::ofstream out;
        if(rank==0){out.open(root/"tangent.csv");out<<std::setprecision(17)
            <<"step,row,col,analytic_m3_pa,fd_m3_pa,linear_relative_residual\n";}
        double time=0.,worst=0.,max_linear=0.;
        for(int step=0;step<2;++step){
            const double h=step==0?.004:.003;
            const Vector p{.2+.02*step,.1-.01*step};
            PressureWaveform w{p,p,Waveform::held};
            if(mode=="alpha"&&step==1){w.kind=Waveform::linear;w.start_pa={.2,.1};}
            if(mode=="be"&&size==1&&step==1){
                const auto saved=reference->checkpoint();
                const auto accepted_path=reference->checkpoint_directory();
                const auto e=reference->evaluate_fields(time,h,p);
                verify_sparse_fields(*reference,time,h,p,e,root);
                require(e.accepted_step==step&&e.start_s==time&&e.dt_s==h,
                        "field probe did not bind to accepted restart clock");
                const auto again=reference->evaluate_fields(time,h,p,e.state);
                require(again.state==e.state&&again.residual==e.residual&&
                        again.inward_volume_m3==e.inward_volume_m3&&
                        again.A==e.A&&again.B==e.B&&again.C==e.C&&again.D==e.D&&
                        again.field_kinds==e.field_kinds,
                        "repeated restart field probe is not reproducible");
                // Bind all exact actions to the same immutable history.
                const auto frozen=reference->evaluate_field_actions(time,h,p,e.state);
                const auto& action=frozen.actions;
                const NativeFsiFieldScales scales{{2.,3.},{5.,7.},{11.,13.},{17.,19.}};
                const auto initial=frozen.scaled_initial(scales);
                require(initial.state==e.state&&initial.variable_scale.size()==e.state.size()&&
                        initial.residual_scale.size()==e.state.size()&&frozen.field_kinds==e.field_kinds,
                        "restart native semantic scale layout");
                require(frozen.state==e.state&&frozen.accepted_step==step&&
                        frozen.start_s==time&&frozen.dt_s==h&&!action.solve_A&&
                        action.residual==e.residual&&action.volume==e.inward_volume_m3,
                        "invalid frozen native action receipt");
                Vector direction(e.state.size());
                auto lo=e.state,hi=e.state;constexpr double eps=1e-7;
                for(std::size_t j=0;j<direction.size();++j){
                    direction[j]=std::sin(.37*(j+1));lo[j]-=eps*direction[j];hi[j]+=eps*direction[j];
                }
                const auto l=reference->evaluate_fields(time,h,p,lo);
                const auto u=reference->evaluate_fields(time,h,p,hi);
                const auto av=action.A(direction),cv=action.C(direction);
                double err=0.,scale=0.;
                for(std::size_t i=0;i<av.size();++i){
                    const double fd=(u.residual[i]-l.residual[i])/(2*eps);
                    err=std::max(err,std::abs(av[i]-fd));scale=std::max(scale,std::abs(fd));
                }
                require(err<=1e-7+2e-4*scale,"restart native A action versus centered residual");
                for(std::size_t i=0;i<cv.size();++i){
                    const double fd=(u.inward_volume_m3[i]-l.inward_volume_m3[i])/(2*eps);
                    require(std::abs(cv[i]-fd)<=1e-10+2e-5*std::abs(fd),"restart native C action versus centered volume");
                }
                for(std::size_t j=0;j<p.size();++j){
                    Vector unit(p.size(),0.);unit[j]=1.;
                    const auto bv=action.B(unit),dv=action.D(unit);
                    auto p0=p,p1=p;p0[j]-=1e-3;p1[j]+=1e-3;
                    const auto l0=reference->evaluate_fields(time,h,p0,e.state);
                    const auto l1=reference->evaluate_fields(time,h,p1,e.state);
                    for(std::size_t i=0;i<bv.size();++i){
                        const double fd=(l1.residual[i]-l0.residual[i])/.002;
                        require(std::abs(bv[i]-fd)<=1e-8+2e-5*std::abs(fd),"restart native B action versus centered load");
                    }
                    for(std::size_t i=0;i<dv.size();++i){
                        const double fd=(l1.inward_volume_m3[i]-l0.inward_volume_m3[i])/.002;
                        require(std::abs(dv[i]-fd)<=1e-10+2e-5*std::abs(fd),"restart native D action versus centered exchange");
                    }
                }
                bool stale=false;
                try{(void)reference->evaluate_fields(0.,h,p);}
                catch(const std::invalid_argument&){stale=true;}
                require(stale,"stale native field probe clock must be rejected");
                require(reference->checkpoint()==saved&&
                        reference->checkpoint_directory()==accepted_path&&
                        !fs::exists(root/"trials"/"full-field-probe-never-write")&&
                        !fs::exists(root/"trials"/"full-field-probe-never-write.vtu"),
                        "restart probe changed or published accepted history");
            }
            auto candidate=a->clone();
            const auto volume=candidate->advance_waveform(time,h,w);
            const auto J=candidate->trial_volume_jacobian();
            const auto& native=dynamic_cast<const EonSimFsiAdapter&>(*candidate);
            if(mode=="be"&&size==1){
                // Read the already solved endpoint from the next window's
                // accepted predictor, then audit it against the OLD history.
                // This never reruns the native nonlinear solve.
                const auto saved=reference->checkpoint();
                const auto candidate_saved=native.checkpoint();
                const auto endpoint=native.evaluate_fields(time+h,h,p).state;
                const auto checked=reference->evaluate_fields(time,h,p,endpoint,true);
                require(checked.convergence&&checked.convergence->passed,
                        "native solved endpoint failed external field gate");
                for(std::size_t k=0;k<volume.size();++k)
                    require(std::abs(checked.inward_volume_m3[k]-volume[k])<=
                        1e-12+1e-8*std::abs(volume[k]),"external gate endpoint exchange parity");
                for(const auto& field:checked.convergence->fields){
                    using Kind=eonsim::FsiExternalFieldKind;
                    const auto kind=field.name=="velocity"?Kind::fluid_velocity:
                        field.name=="pressure"?Kind::fluid_pressure:
                        field.name=="mesh"?Kind::mesh_displacement:Kind::solid_velocity;
                    double norm=0.;std::size_t count=0;
                    for(std::size_t i=0;i<checked.residual.size();++i)
                        if(checked.field_kinds[i]==kind){
                            norm=std::hypot(norm,checked.residual[i]/field.tolerance.residual_scale);++count;
                        }
                    const double rms=count?norm/std::sqrt(double(count)):0.;
                    require(count==static_cast<std::size_t>(field.equation_rows)&&
                            std::abs(rms-field.rms)<=1e-13+1e-6*std::max(rms,field.rms),
                            "independent native field RMS audit");
                }
                require(reference->checkpoint()==saved&&native.checkpoint()==candidate_saved,
                        "native convergence probe changed accepted generation");
                if(step==0)verify_full_field_rollback(*reference,endpoint,p,checked.inward_volume_m3,h,root);
                const auto old=external->checkpoint();
                const auto old_path=external->checkpoint_directory();
                const auto published_count=[&]{
                    std::size_t count=0;
                    for(const auto& entry:fs::directory_iterator(root/"trials"))
                        if(fs::is_regular_file(entry.path()/"checkpoint"/"current"))++count;
                    return count;
                };
                const auto publications=published_count();
                if(step==0){
                    const auto predictor=external->evaluate_fields(time,h,p).state;
                    bool refused=false;
                    try{(void)external->accept_fields(time,h,p,predictor);}
                    catch(const TrialFailure&){refused=true;}
                    require(refused,"unconverged external candidate must not commit");
                    refused=false;
                    try{(void)external->accept_fields(time,h,p,{});}
                    catch(const std::invalid_argument&){refused=true;}
                    require(refused,"empty external candidate must fail closed");
                    require(external->checkpoint()==old&&external->checkpoint_directory()==old_path&&
                            publications==published_count(),"rejected external candidate published a generation");
                }
                const auto accepted=external->accept_fields(time,h,p,endpoint);
                require(external->time_s()==time+h&&external->accepted_step()==step+1&&
                        external->checkpoint_directory()!=old_path&&
                        external->trial_volume_jacobian().empty()&&
                        external->trial_tangent_action_calls()==0&&
                        external->trial_tangent_pc_calls()==0&&
                        external->trial_tangent_iterations()==0,
                        "external acceptance did not publish an independent candidate generation");
                require(published_count()==publications+1,"external acceptance must publish exactly one generation");
                require(accepted==volume,"external acceptance exchange differs from native solve");
                const auto& expected=native.exchanges();
                const auto& actual=external->exchanges();
                require(expected.size()==actual.size(),"external physical receipt shape");
                for(std::size_t k=0;k<actual.size();++k){
                    require(actual[k].outward_pressure_work_j==expected[k].outward_pressure_work_j&&
                            actual[k].volume_before_m3==expected[k].volume_before_m3&&
                            actual[k].volume_after_m3==expected[k].volume_after_m3,
                            "external physical receipt differs from native solve");
                }
                require(external->evaluate_fields(time+h,h,p).state==endpoint,
                        "external acceptance changed the supplied reduced state");
                require(reference->checkpoint()==saved&&native.checkpoint()==candidate_saved,
                        "external acceptance changed another accepted descriptor");
                // Independently restore the external generation before the
                // second step; its accepted predecessor must be identical.
                const auto committed=external->checkpoint();
                auto restarted=make(true);
                restarted->restore_checkpoint(committed);
                require(restarted->checkpoint()==committed&&
                        restarted->evaluate_fields(time+h,h,p).state==endpoint,
                        "external accepted generation failed restart");
                bool stale=false;
                try{(void)restarted->accept_fields(time,h,p,endpoint);}
                catch(const std::invalid_argument&){stale=true;}
                require(stale&&restarted->checkpoint()==committed,"external stale clock must fail closed");
                if(rank==0){
                    // Raw receipts only; the standalone Python audit independently
                    // reconstructs mass, BE transport, pressure work and parity.
                    const auto write_row=[&](const char* source,const eonsim::FsiExternalExchange& x,double returned){
                        external_ledger<<source<<','<<x.step<<','<<x.tag<<','<<x.start_s<<','<<x.end_s<<','
                            <<x.dt_s<<','<<x.pressure_pa<<','<<x.area_m2<<','<<x.outward_flow_m3_s<<','
                            <<x.outward_volume_m3<<','<<x.outward_pressure_work_j<<','
                            <<x.volume_before_m3<<','<<x.volume_after_m3<<','<<returned<<'\n';
                    };
                    for(std::size_t k=0;k<actual.size();++k){
                        write_row("native",expected[k],volume[k]);
                        write_row("external",actual[k],accepted[k]);
                    }
                    require(bool(external_ledger),"external ledger write");
                    // Reopen concrete accepted generations. Native checkpoint I/O
                    // is used only to read raw vectors, never to integrate geometry.
                    const auto signature=eonsim::fsi_external_checkpoint_signature(*mesh,exact_cfg,std::vector<int>{1,7});
                    const std::map<std::string,std::size_t> sizes{
                        {"reduced",endpoint.size()},{"physical",10*mesh->nodes.size()},
                        {"solid_displacement",3*mesh->nodes.size()},{"rigid",2}};
                    const auto export_fields=[&](const char* source,const EonSimFsiAdapter& model){
                        const auto raw=eonsim::read_checkpoint(model.checkpoint_directory(),*mesh,signature,sizes);
                        require(raw.step==step+1&&raw.time==time+h,"raw accepted field clock");
                        const auto& field=raw.fields.at("physical");
                        const auto& solid=raw.fields.at("solid_displacement");
                        for(std::size_t i=0;i<mesh->nodes.size();++i){
                            external_fields<<source<<','<<raw.step<<','<<i;
                            for(std::size_t k=0;k<10;++k)external_fields<<','<<field[10*i+k];
                            for(std::size_t k=0;k<3;++k)external_fields<<','<<solid[3*i+k];
                            external_fields<<'\n';
                        }
                    };
                    export_fields("native",native);export_fields("external",*external);
                    require(bool(external_fields),"raw accepted field write");
                }
                if(step==0)verify_external_recovery(comm,mesh,exact_cfg,root,*external,endpoint,.003,
                                                     Vector{.22,.09});
                external=std::move(restarted);
            }
            require(J.size()==2&&J[0].size()==2&&J[1].size()==2,"exact native response shape");
            require(J[0][0]>0&&J[1][1]>0&&std::abs(J[0][1])>1e-10&&std::abs(J[1][0])>1e-10,
                    "exact native cross-port response");
            require(candidate->clone()->trial_volume_jacobian().empty(),"cloning must retire prior tangent receipt");
            max_linear=std::max(max_linear,native.trial_tangent_residual());
            require((native.trial_tangent_action_calls()>0)==matrixfree,"native tangent action execution receipt");
            require((native.trial_tangent_pc_calls()>0)==(mode=="blockpc"),"native block PC execution receipt");
            if(mode=="blockpc")require(native.trial_tangent_iterations()>0,"native FGMRES iteration receipt");
            // Both centered perturbations start from the same accepted field;
            // their native solver never requests a tangent factorization.
            constexpr double delta=1e-3;
            for(std::size_t j=0;j<2;++j){
                auto w0=w,w1=w;w0.end_pa[j]-=delta;w1.end_pa[j]+=delta;
                if(w.kind==Waveform::held){w0.start_pa=w0.end_pa;w1.start_pa=w1.end_pa;}
                auto lo=reference->clone(),hi=reference->clone();
                const auto v0=lo->advance_waveform(time,h,w0),v1=hi->advance_waveform(time,h,w1);
                for(std::size_t i=0;i<2;++i){
                    const double fd=(v1[i]-v0[i])/(2*delta);
                    const double error=std::abs(fd-J[i][j]);
                    worst=std::max(worst,error);
                    require(error<=1e-10+2e-4*std::abs(fd),"native exact FSI tangent differs from centered FD");
                    if(rank==0)out<<step+1<<','<<i<<','<<j<<','<<J[i][j]<<','<<fd<<','
                                   <<native.trial_tangent_residual()<<'\n';
                }
            }
            const auto plain=reference->advance_waveform(time,h,w);
            require(plain==volume&&reference->trial_volume_jacobian().empty(),"opt-in tangent changed native primal trajectory");
            // Restore concrete accepted generation to exercise ephemeral
            // receipt retirement and bind the next derivative to new history.
            a->restore_checkpoint(candidate->checkpoint());
            require(a->trial_volume_jacobian().empty(),"restart retained stale tangent");
            time+=h;
        }
        auto ring=[&](bool exact){
            std::vector<std::unique_ptr<Model>> m;m.push_back(make(exact));
            m.push_back(std::make_unique<Resistor>(100.,.2));
            m.push_back(std::make_unique<Resistor>(100.,.1));
            return Coupler(std::move(m),{{"p1",{{0,0},{1,0}},.2},{"p7",{{0,1},{2,0}},.1}});
        };
        auto exact=ring(true),fd=ring(false);Options o;
        o.pressure_scale_pa=1.;o.flow_scale_m3_s=.01;o.abs_flow_tol=1e-10;
        o.rel_flow_tol=1e-8;o.fd_relative_step=1e-5;
        auto e=exact.step(.004,o),f=fd.step(.004,o);
        require(e.model_trials<f.model_trials,"native implicit response did not reduce nonlinear model trials");
        for(std::size_t i=0;i<2;++i){
            require(std::abs(e.pressure_pa[i]-f.pressure_pa[i])<1e-6,"exact/FD outer pressure parity");
            require(std::abs(e.inward_volume_m3[0][i]-f.inward_volume_m3[0][i])<1e-11,"exact/FD outer volume parity");
        }
        if(mode=="be"&&size==1){
            auto cold=make(false);
            verify_full_field_newton(*cold,exact,e,root);
        }
        auto incompatible=exact_cfg;incompatible.time_integration.scheme=eonsim::TimeScheme::generalized_alpha;incompatible.fsi.svfsi_time_integration=true;
        bool refused=false;
        try{EonSimFsiAdapter unsupported(comm,mesh,incompatible,std::vector<int>{1,7},root/"wrong");}
        catch(const std::invalid_argument&){refused=true;}
        require(refused,"unsupported svFSI alpha exact tangent must fail closed");
        if(rank==0){
            if(external){
                external_ledger.close();external_fields.close();
                require(bool(external_ledger)&&bool(external_fields),"external evidence close");
            }
            out.close();require(bool(out),"exact tangent evidence write");
            std::cout<<std::setprecision(17)<<"native FSI exact port tangent ranks="<<size
                <<" max_abs_error_m3_pa="<<worst<<" max_relative_linear_residual="<<max_linear
                <<" model_trials_exact="<<e.model_trials<<" model_trials_fd="<<f.model_trials<<'\n';
        }
    }catch(const std::exception& e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';status=1;}
    int result=0;MPI_Allreduce(&status,&result,1,MPI_INT,MPI_MAX,comm);PetscFinalize();return result;
}
