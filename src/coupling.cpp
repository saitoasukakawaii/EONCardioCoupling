#include <eoncardiocoupling/coupling.hpp>
#include "coupling_trials.hpp"
#include "sparse.hpp"
#include <eoncardiocoupling/reduced_petsc.hpp>
#ifdef EON_COUPLING_HAS_PETSC
#include "petsc_solver.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace eon::cardio::coupling {
namespace {
bool finite(double x) { return std::isfinite(x); }
bool positive(double x) { return finite(x) && x > 0; }
void validate(const Options& o) {
    if (!positive(o.abs_flow_tol) || !finite(o.rel_flow_tol) || o.rel_flow_tol < 0 ||
        !positive(o.pressure_scale_pa) || !positive(o.flow_scale_m3_s) ||
        !positive(o.fd_relative_step) || o.fd_relative_step >= 0.1 ||
        !o.max_iterations || !o.max_backtracks || !o.parallel_models ||
        !o.gmres_restart || !o.gmres_max_iterations || !positive(o.gmres_relative_tol) ||
        o.gmres_relative_tol >= 1 ||
        (o.waveform != Waveform::held && o.waveform != Waveform::linear) ||
        (o.linear_solver != LinearSolver::dense && o.linear_solver != LinearSolver::sparse_gmres &&
         o.linear_solver != LinearSolver::petsc_gmres && o.linear_solver != LinearSolver::petsc_reduced) ||
        (o.petsc_preconditioner!=PetscPreconditioner::jacobi&&o.petsc_preconditioner!=PetscPreconditioner::ilu&&
         o.petsc_preconditioner!=PetscPreconditioner::interface_schur) ||
        (o.sparse_preconditioner!=SparsePreconditioner::jacobi&&o.sparse_preconditioner!=SparsePreconditioner::interface_schur))
        throw std::invalid_argument("Invalid coupling Newton options");
    if(o.inexact_newton&&(o.linear_solver==LinearSolver::dense||!positive(o.forcing_max)||
       o.forcing_max>=1.||o.forcing_max<10*o.gmres_relative_tol||!positive(o.forcing_gamma)||
       o.forcing_gamma>1.||!positive(o.forcing_power)||o.forcing_power>2.))
        throw std::invalid_argument("Invalid inexact Newton forcing options");
    if(o.linear_solver==LinearSolver::petsc_reduced&&o.petsc_preconditioner==PetscPreconditioner::ilu)
        throw std::invalid_argument("Reduced MatShell supports Jacobi or interface Schur, not assembled ILU");
#ifndef EON_COUPLING_HAS_PETSC
    if(o.linear_solver==LinearSolver::petsc_gmres||o.linear_solver==LinearSolver::petsc_reduced)
        throw std::invalid_argument("PETSc backend was not built");
#else
    if(o.linear_solver==LinearSolver::petsc_gmres||o.linear_solver==LinearSolver::petsc_reduced)
        detail::require_petsc();
#endif
}
using detail::Evaluation;
using detail::Models;
using detail::PortMap;

struct Candidate {
    Models models;
    StepReport report;
};

// Partial pivoting in scaled pressure/flow coordinates, no external dependency.
Vector solve(Matrix a, Vector b) {
    const std::size_t n = b.size();
    Vector scale(n);
    for(std::size_t i=0;i<n;++i){for(double v:a[i]){if(!finite(v))throw TrialFailure("Nonfinite interface Jacobian");scale[i]=std::max(scale[i],std::abs(v));}
        if(scale[i]==0)throw TrialFailure("Zero interface Jacobian row");}
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p=k;
        for(std::size_t i=k+1;i<n;++i)if(std::abs(a[i][k])/scale[i]>std::abs(a[p][k])/scale[p])p=i;
        if(!(std::abs(a[p][k])>scale[p]*std::numeric_limits<double>::epsilon()*32))throw TrialFailure("Singular or ill-conditioned interface Jacobian; check pressure reference");
        std::swap(a[k],a[p]);std::swap(b[k],b[p]);std::swap(scale[k],scale[p]);
        for (std::size_t i = k+1; i < n; ++i) {
            const double f = a[i][k]/a[k][k];
            for (std::size_t j = k+1; j < n; ++j) a[i][j] -= f*a[k][j];
            b[i] -= f*b[k];
            a[i][k] = 0;
        }
    }
    Vector x(n);
    for (std::size_t i = n; i-- > 0;) {
        double rhs = b[i];
        for (std::size_t j = i+1; j < n; ++j) rhs -= a[i][j]*x[j];
        x[i] = rhs/a[i][i];
        if (!finite(x[i])) throw TrialFailure("Nonfinite interface Newton direction");
    }
    return x;
}
double norm(const Evaluation& e, double scale) {
    double v = 0;
    for (double x : e.residual) v = std::max(v, std::abs(x)/scale);
    if (!finite(v)) throw TrialFailure("Nonfinite scaled residual");
    return v;
}
bool converged(const Evaluation& e, const Options& o) {
    for (std::size_t j = 0; j < e.residual.size(); ++j) {
        const double tol = o.abs_flow_tol + o.rel_flow_tol*e.magnitude[j];
        if (!finite(tol)) throw TrialFailure("Nonfinite junction tolerance");
        if (std::abs(e.residual[j]) > tol) return false;
    }
    return true;
}

// Recompute the ledger from exactly the volumes and endpoint order a caller
// will see. This also catches cancellation across two adaptive half windows.
Vector audit_volumes(const std::vector<Junction>& junctions, const Matrix& volumes,
                     double h, const Options& o) {
    Vector residual(junctions.size());
    for (std::size_t j = 0; j < junctions.size(); ++j) {
        double magnitude = 0;
        for (auto port : junctions[j].ports) {
            const double v = volumes[port.model][port.port];
            residual[j] += v;
            magnitude += std::abs(v);
        }
        const double tol = h * o.abs_flow_tol + o.rel_flow_tol * magnitude;
        if (!finite(tol) || !finite(residual[j]) || std::abs(residual[j]) > tol)
            throw TrialFailure("Committed volume imbalance at junction " + junctions[j].name);
    }
    return residual;
}

struct WindowSolver {
    const std::vector<Junction>& junctions;
    const PortMap& map;
    const Options& options;

    Candidate solve_window(const Models& models, const Vector& pressure, double start, double h) const;
};

Candidate WindowSolver::solve_window(const Models& models, const Vector& pressure,
                                     double start, double h) const {
    const auto& o = options;
    validate(o);
    if(o.parallel_models>1)for(const auto& m:models)
        if(!m->supports_parallel_trials())throw std::invalid_argument("Model requires serial trial dispatch");
    const double end = start + h;
    if (!positive(h) || !finite(end) || end <= start)
        throw std::invalid_argument("Unrepresentable coupling interval");
    h = end - start;
    const std::size_t n = junctions.size();
    const bool sparse_schur=o.sparse_preconditioner==SparsePreconditioner::interface_schur;
    const bool petsc_schur=o.petsc_preconditioner==PetscPreconditioner::interface_schur;
    const bool shell=o.linear_solver==LinearSolver::petsc_reduced;
    namespace lin=linearization;
    if((sparse_schur&&o.linear_solver!=LinearSolver::sparse_gmres)||
       (petsc_schur&&o.linear_solver!=LinearSolver::petsc_gmres&&!shell))
        throw std::invalid_argument("Schur preconditioner selected for inactive linear solver");
    if(sparse_schur||petsc_schur)detail::InterfaceSchur::validate(n,o);
    else if(!o.schur_retained_junctions.empty())
        throw std::invalid_argument("Retained junctions require the interface Schur preconditioner");
    std::size_t linear_iterations = 0, linear_retries=0;
    double previous_rhs_norm=0.;Vector forcing_targets,achieved_residuals;
    std::size_t matvecs=0,pc_calls=0,peak_pc_entries=0;
    detail::WindowTrials trials(models, map, pressure, start, end, o);
    auto worst_context=[&](const Evaluation& e){
        std::size_t worst=0;double value=-1.;
        for(std::size_t j=0;j<n;++j){const double tol=o.abs_flow_tol+o.rel_flow_tol*e.magnitude[j];const double ratio=std::abs(e.residual[j])/tol;if(ratio>value){worst=j;value=ratio;}}
        return std::string("; worst residual junction ")+junctions[worst].name;
    };
    Vector p = pressure;
    Evaluation e = trials.evaluate(p);
    for (std::size_t iter = 0; ; ++iter) {
        if (converged(e, o)) {
            auto volume_residual = audit_volumes(junctions, e.volumes, h, o);
            StepReport report{};
            report.start_s = start;
            report.end_s = end;
            report.pressure_pa = std::move(p);
            report.inward_volume_m3 = std::move(e.volumes);
            report.junction_volume_residual_m3 = std::move(volume_residual);
            report.newton_iterations = iter;
            report.trial_evaluations = trials.evaluations();
            report.model_trials = trials.model_trials();
            report.linear_iterations = linear_iterations;
            report.forcing_targets=std::move(forcing_targets);report.achieved_linear_relative_residuals=std::move(achieved_residuals);
            report.inexact_linear_retries=linear_retries;
            report.reduced_matvecs=matvecs;report.reduced_pc_applications=pc_calls;
            report.peak_reduced_pc_entries=peak_pc_entries;
            return {std::move(e.models), std::move(report)};
        }
        if (iter >= o.max_iterations) throw TrialFailure("Interface Newton iteration limit reached"+worst_context(e));
        const bool dense = o.linear_solver == LinearSolver::dense;
        Matrix matrix;
        if (dense) matrix.assign(n, Vector(n));
        detail::Sparse sparse(shell || dense ? 0 : n);
        lin::ReducedSparseMatrix approximate(shell?n:0);
        std::vector<lin::DomainActions> actions;
        if(shell)actions.reserve(models.size());
        // Model-local derivatives: only rows/columns touched by a domain can
        // be nonzero. Multiple ports on the same junction accumulate by chain rule.
        for(std::size_t i=0;i<models.size();++i){
            const auto m = map[i].size();
            auto jac = trials.jacobian(i, p, e);
            if(jac.size()!=m)throw std::logic_error("Incorrect model Jacobian size");
            for(std::size_t l=0;l<m;++l){
                if(jac[l].size()!=m)throw std::logic_error("Incorrect model Jacobian row size");
                for(std::size_t k=0;k<m;++k){
                    const auto row=map[i][l],col=map[i][k];
                    if(!finite(jac[l][k]))throw TrialFailure("Nonfinite local Jacobian");
                    if(shell){
                        // MatShell keeps physical local dV/dp. The PC sees
                        // only requested entries, including repeated port
                        // aliases on the SAME global junction.
                        if((petsc_schur||row==col)&&jac[l][k]!=0.){
                            auto& entry=approximate[row][col];entry+=jac[l][k];
                            if(!finite(entry))throw TrialFailure("Nonfinite reduced preconditioner");
                        }
                    }else{
                        const double v=(jac[l][k]/h)*(o.pressure_scale_pa/o.flow_scale_m3_s);
                        if(!finite(v))throw TrialFailure("Nonfinite local Jacobian");
                        if (v != 0) {
                            auto& entry = dense ? matrix[row][col] : sparse[row][col];
                            entry += v;
                            if (!finite(entry)) throw TrialFailure("Nonfinite assembled Jacobian");
                        }
                    }
                }
            }
            if(shell){
                // Domain state is already condensed by the accepted
                // nonlinear trial. Expose only its frozen port map; this
                // is NOT an unreduced physical-field Newton system.
                lin::DomainActions a;
                a.volume=e.volumes[i];
                const auto empty=[](const Vector&){return Vector{};};
                a.A=empty;a.solve_A=empty;a.B=empty;
                a.C=[m](const Vector&){return Vector(m);};
                a.D=[jac=std::move(jac),m](const Vector& x){
                    if(x.size()!=m)throw std::logic_error("Frozen port action shape");
                    Vector y(m);
                    for(std::size_t l=0;l<m;++l)for(std::size_t k=0;k<m;++k)y[l]+=jac[l][k]*x[k];
                    return y;
                };
                actions.push_back(std::move(a));
            }
        }
        std::unique_ptr<lin::ReducedOperator> op;
        if(shell){
            op=std::make_unique<lin::ReducedOperator>(std::move(actions),map,n);
            std::size_t entries=0;for(const auto& row:approximate)entries+=row.size();
            peak_pc_entries=std::max(peak_pc_entries,entries);
        }
        Vector rhs(n);
        // For the shell retain physical units throughout the linear solver.
        // The existing line search still consumes a pressure-scaled step.
        if(shell)rhs=op->rhs();
        else for(std::size_t i=0;i<n;++i)rhs[i]=-e.residual[i]/o.flow_scale_m3_s;
        Vector dx;
        auto linear_solve=[&](const Options& linear){
            if(shell){
                lin::ReducedPetscOptions opts;
                opts.preconditioner=petsc_schur?lin::ReducedPC::interface_schur:lin::ReducedPC::jacobi;
                opts.approximate=approximate;
                opts.relative_tol=linear.gmres_relative_tol;
                // Integrated-volume residuals are reconstructed by summing
                // opposing physical port exchanges. Near convergence their
                // roundoff need not scale with the much smaller Newton RHS.
                // Reserve at most one percent of the physical absolute
                // flow acceptance budget for the linear absolute tolerance.
                // The unscaled nonlinear and forcing tests still decide acceptance.
                opts.absolute_tol_m3=.01*h*o.abs_flow_tol;
                // Inexact Newton is a *relative* forcing contract even near
                // nonlinear convergence. An unrelated physical absolute
                // stopping threshold must never let KSP terminate before
                // it satisfies this iteration's requested relative norm.
                if(o.inexact_newton)
                    opts.absolute_tol_m3=std::min(opts.absolute_tol_m3,
                        .1*opts.relative_tol*detail::norm2(rhs));
                if(!finite(opts.absolute_tol_m3))throw TrialFailure("Nonfinite reduced absolute tolerance");
                opts.restart=linear.gmres_restart;opts.max_iterations=linear.gmres_max_iterations;
                opts.schur_retained_junctions=linear.schur_retained_junctions;
                opts.schur_interior_block_size=linear.schur_interior_block_size;
                opts.schur_max_retained=linear.schur_max_retained;
                auto result=lin::solve_reduced_petsc(*op,opts);
                linear_iterations+=result.iterations;matvecs+=result.matvecs;pc_calls+=result.pc_applications;
                auto dx=std::move(result.correction.pressure_pa);
                for(auto& x:dx){x/=o.pressure_scale_pa;if(!finite(x))throw TrialFailure("Nonfinite reduced Newton direction");}
                return dx;
            }
            if(o.linear_solver==LinearSolver::sparse_gmres)return detail::gmres(sparse,rhs,linear,linear_iterations);
#ifdef EON_COUPLING_HAS_PETSC
            if(o.linear_solver==LinearSolver::petsc_gmres)return detail::petsc_gmres(sparse,rhs,linear,linear_iterations);
#endif
            // Dense solves never participate in the inexact retry branch.
            ++linear_iterations;
            return solve(std::move(matrix), std::move(rhs));
        };
        if(o.inexact_newton){
            // Forcing follows the last ACCEPTED nonlinear residual only.
            // Keep the existing linear solver's tolerance guard factor (10)
            // distinct from the actual required unpreconditioned norm.
            const double rn=detail::norm2(rhs),floor=10*o.gmres_relative_tol;
            if(!positive(rn))throw TrialFailure("Invalid inexact Newton RHS norm");
            const double ratio=previous_rhs_norm>0.?std::min(1.,rn/previous_rhs_norm):1.;
            const double eta=previous_rhs_norm>0.?std::clamp(o.forcing_gamma*std::pow(ratio,o.forcing_power),floor,o.forcing_max):o.forcing_max;
            auto actual=[&](const Vector& direction){
                Vector r(n);
                if(shell){
                    Vector physical=direction;
                    for(auto& v:physical)v*=o.pressure_scale_pa;
                    r=op->apply(physical);
                    for(std::size_t i=0;i<n;++i)r[i]-=rhs[i];
                }else for(std::size_t i=0;i<n;++i){
                    r[i]=-rhs[i];for(auto [j,a]:sparse[i])r[i]+=a*direction[j];
                }
                const double value=detail::norm2(r)/rn;
                if(!finite(value))throw TrialFailure("Nonfinite inexact Newton true residual");
                return value;
            };
            Options loose=o;loose.gmres_relative_tol=std::max(o.gmres_relative_tol,eta*.1);
            double achieved=0.;
            try{
                dx=linear_solve(loose);achieved=actual(dx);
                if(achieved>eta)throw TrialFailure("Relaxed solve violates Newton forcing bound");
            }catch(const TrialFailure&){
                if(loose.gmres_relative_tol<=o.gmres_relative_tol)throw;
                ++linear_retries;dx=linear_solve(o);achieved=actual(dx);
                if(achieved>eta)throw TrialFailure("Strict retry violates Newton forcing bound");
            }
            forcing_targets.push_back(eta);achieved_residuals.push_back(achieved);previous_rhs_norm=rn;
        }else dx=linear_solve(o);
        const double old_norm = norm(e, o.flow_scale_m3_s);
        bool accepted = false;
        double alpha = 1;
        for (std::size_t k = 0; k < o.max_backtracks; ++k, alpha *= 0.5) {
            Vector trial = p;
            for (std::size_t j = 0; j < n; ++j) trial[j] += alpha*o.pressure_scale_pa*dx[j];
            try {
                auto candidate = trials.evaluate(trial);
                if (converged(candidate, o) || norm(candidate, o.flow_scale_m3_s) < old_norm*(1-1e-4*alpha)) {
                    p.swap(trial); e = std::move(candidate); accepted = true; break;
                }
            } catch (const TrialFailure&) { /* reduce line-search length */ }
        }
        if (!accepted) throw TrialFailure("Interface Newton line search failed"+worst_context(e));
    }
}

// All potentially throwing work precedes publication. Topology validation
// fixes the pressure vector length for the lifetime of a coupler.
StepReport publish(Candidate&& accepted, Models& models, Vector& pressure, double& time) {
    auto& report = accepted.report;
    std::copy(report.pressure_pa.begin(), report.pressure_pa.end(), pressure.begin());
    models.swap(accepted.models);
    time = report.end_s;
    return std::move(report);
}
} // namespace

StepReport Coupler::step(double h, const Options& o) {
    const WindowSolver solver{junctions_, port_to_junction_, o};
    return publish(solver.solve_window(models_, pressure_, time_, h), models_, pressure_, time_);
}

StepReport Coupler::step_with_retry(double h, double min_h, const Options& o, std::size_t retries) {
    if (!positive(h) || !positive(min_h) || min_h > h)
        throw std::invalid_argument("Invalid retry interval bounds");
    for (std::size_t k = 0; ; ++k) {
        try { auto report = step(h, o); report.rejected_steps = k; return report; }
        catch (const TrialFailure&) {
            if (k >= retries || h <= min_h) throw;
            h = std::max(min_h, h*0.5);
        }
    }
}

Vector Model::advance_waveform(double t,double h,const PressureWaveform& p){
    if(p.kind!=Waveform::held)throw std::invalid_argument("Model does not support linear pressure waveforms");
    return advance(t,h,p.end_pa);
}
std::string Model::checkpoint() const {throw std::logic_error("Model has no persistent checkpoint implementation");}
void Model::restore_checkpoint(const std::string&){throw std::logic_error("Model has no persistent checkpoint implementation");}
StepReport Coupler::step_adaptive(double h,double min_h,const Options& o,const AdaptiveOptions& a){
    if(!positive(h)||!positive(min_h)||min_h>h||!positive(a.pressure_abs_pa)||!positive(a.volume_abs_m3)||
       !finite(a.pressure_rel)||a.pressure_rel<0||!finite(a.volume_rel)||a.volume_rel<0)
        throw std::invalid_argument("Invalid adaptive step controls");
    for(std::size_t k=0;;++k){
        try{
            const double end=time_+h,mid=time_+(end-time_)*.5;
            if(!finite(end)||mid<=time_||mid>=end)
                throw TrialFailure("Unrepresentable adaptive half step");
            const WindowSolver solver{junctions_, port_to_junction_, o};
            // Discard coarse model state immediately. Both initial solves
            // read the same accepted models without cloning the network.
            const auto r = solver.solve_window(models_, pressure_, time_, end-time_).report;
            auto first = solver.solve_window(models_, pressure_, time_, mid-time_);
            const auto& f = first.report;
            auto second = solver.solve_window(first.models, f.pressure_pa, f.end_s, end-f.end_s);
            auto& g = second.report;
            if(r.end_s!=end||f.end_s!=mid||g.end_s!=end)
                throw TrialFailure("Adaptive clock mismatch");
            double err=0.;
            auto compare=[&](double x,double y,double at,double rt){
                const double scale=at+rt*std::max(std::abs(x),std::abs(y));
                const double d=std::abs(x-y)/scale;
                if(!positive(scale)||!finite(d))throw TrialFailure("Nonfinite adaptive estimate");
                err=std::max(err,d);
            };
            for(std::size_t j=0;j<r.pressure_pa.size();++j)compare(r.pressure_pa[j],g.pressure_pa[j],a.pressure_abs_pa,a.pressure_rel);
            for(std::size_t i=0;i<g.inward_volume_m3.size();++i)for(std::size_t j=0;j<g.inward_volume_m3[i].size();++j){
                g.inward_volume_m3[i][j]+=f.inward_volume_m3[i][j];compare(r.inward_volume_m3[i][j],g.inward_volume_m3[i][j],a.volume_abs_m3,a.volume_rel);
            }
            if(err>1)throw TrialFailure("Adaptive interface error above tolerance");
            g.junction_volume_residual_m3 = audit_volumes(junctions_, g.inward_volume_m3, end-time_, o);
            g.start_s=time_;g.estimated_interface_error=err;g.rejected_steps=k;
            g.newton_iterations+=r.newton_iterations+f.newton_iterations;g.trial_evaluations+=r.trial_evaluations+f.trial_evaluations;
            g.model_trials+=r.model_trials+f.model_trials;g.linear_iterations+=r.linear_iterations+f.linear_iterations;
            g.inexact_linear_retries+=r.inexact_linear_retries+f.inexact_linear_retries;
            g.reduced_matvecs+=r.reduced_matvecs+f.reduced_matvecs;
            g.reduced_pc_applications+=r.reduced_pc_applications+f.reduced_pc_applications;
            g.peak_reduced_pc_entries=std::max({g.peak_reduced_pc_entries,r.peak_reduced_pc_entries,f.peak_reduced_pc_entries});
            auto append=[](Vector& final,const Vector& full,const Vector& first){
                Vector all=full;all.insert(all.end(),first.begin(),first.end());all.insert(all.end(),final.begin(),final.end());final.swap(all);
            };
            append(g.forcing_targets,r.forcing_targets,f.forcing_targets);
            append(g.achieved_linear_relative_residuals,r.achieved_linear_relative_residuals,f.achieved_linear_relative_residuals);
            return publish(std::move(second), models_, pressure_, time_);
        }catch(const TrialFailure&){if(k>=a.max_retries||h<=min_h)throw;h=std::max(min_h,h/2);}
    }
}
} // namespace eon::cardio::coupling
