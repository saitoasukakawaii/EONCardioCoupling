# Interface contract and numerical method

## Canonical variables and sign

| Quantity | Unit | Convention |
|---|---|---|
| time / macro step | s | common clock |
| pressure | Pa | static gauge pressure, common reference in all domains |
| volume | m³ | positive INTO the domain at its port |
| average flow | m³/s | integrated volume divided by actual macro step |

At a physical connection of two domains, their outward normals point oppositely; hence the two inward signed volumes must sum to zero. A bifurcation generalizes this to all connected ports. Do not impose an additional flow condition on a port already receiving pressure unless the domain formulation explicitly supports it.

The first release supports ideal, massless static-pressure junctions. Local losses, gravitational head differences, total-pressure continuity, interface compliance and vessel wall displacement are **not** represented by the junction itself. A component model may represent losses, but these must not be double counted. Gauge pressure must be consistent across domains.

## Discrete interface system

For a macro interval `[t_n, t_n+h]`, define one unknown pressure `p_j` per junction, held constant for the entire interval. Model `i` maps its initial state and all its port pressures to a candidate end state and port volumes `V_i,k = integral Q_in,i,k dt`. The junction residual is

```
F_j(p) = (1/h) sum_{(i,k) in J_j} V_i,k(p).
```

The accepted state satisfies `|F_j| <= abs_flow_tol + rel_flow_tol * sum |V_i,k|/h` at every junction. The same temporal quadrature must be used for storage evolution and boundary volume accounting inside each model. Using end-step flow for an RK4 volume update in general violates this requirement.

The default driver scales pressure by `pressure_scale_pa` and flow by `flow_scale_m3_s`. It assembles model-local derivatives directly into the dense Newton system, uses scaled partial pivoting and backtracks against the infinity norm of the scaled residual. A model can supply a derivative from its committed state or its current candidate. The fallback perturbs only that model, trying the negative direction if the positive perturbation fails. Each connected component needs a pressure reference or a pressure-sensitive storage mechanism for a well-posed solve. A zero residual can still hide a nonunique equilibrium. The [architecture review](architecture-review.md) describes the separate sparse and distributed paths.

## Transaction contract

- `clone()` must deep-copy all mutable physical and numerical state, including history, internal clocks, adaptive integrator state and caches that influence results. No shared mutable resources, external writes, or uncontrolled randomness in trial steps.
- `advance(t,h,p)` operates on the clone only; it returns one volume per port, in the exact registered order. Domain substeps must cover the common interval exactly and enforce their own stability constraints.
- Numerical errors are reported as `TrialFailure`; invalid topology, wrong vector lengths or programmer errors are not treated as recoverable steps.
- A clock-aware model implements `validate_checkpoint_time` as a local, read-only check. Construction, clone, advancement and persistence must agree with the common clock. The registered port count must survive each operation.
- Accepted volumes are summed in declared endpoint order and checked against `h * abs_flow_tol + rel_flow_tol * sum(abs(V))`. Adaptive step doubling repeats that audit on the combined half-step volumes.
- The accepted trial instances replace the old instances atomically at the coordinator level. References from `model()` must not be kept across accepted steps; re-acquire them. A caller cannot rely on identity of the replaced instances.
- `step_with_retry(h,min_h,...)` halves h upon `TrialFailure`. It does not invent data, reinitialize any domain, or advance beyond the accepted interval. No step-size accuracy estimator is provided.

## 1D adapter implementation requirements

For a nonlinear 1D vessel, map the physical state `(A,Q)` to pressure through its own tube law and determine one incoming characteristic (at a subcritical boundary) from the common pressure and the outgoing characteristic. Define `Q_in = +Q` at the proximal boundary, `Q_in = -Q` at the distal boundary for the conventional axial coordinate. Generalize to the actual solver coordinate orientation. Enforce positive cross-sectional area, valid subcritical/supercritical boundary characteristic count and CFL; use flux quadrature consistent with the discrete continuity equation. Preserve limiter/DG stage states on cloning. Do not reset 1D fields during pressure iterations. Do not silently extrapolate a pressure when the boundary is incompatible with the characteristic structure.

The reference linear tube solves `p_t + rho*c²/A * Q_x = 0`, `Q_t + A/rho * p_x = 0`. With `Z = rho*c/A`, the characteristics `w± = p ± ZQ` propagate at ±c. Prescribing pressure at the proximal end gives `w+ = 2p_b - w-`; distal gives `w- = 2p_b - w+`. The upwind scheme integrates boundary fluxes at each CFL-limited substep and uses `A/(rho*c²) * integral(p-p_initial) dx` to calculate storage change independently. The model is linearized, inviscid and uniform, not a general arterial or venous solver.

The constant-pressure macro scheme is low order in time. Before claiming accuracy, assess time-step, space-step, and tolerance sensitivity; higher-order waveform exchange, stage-consistent coupling, and synchronized implicit methods are later work.

## v0.2 extensions

Local model Jacobians are derivatives of integrated inward volume with respect to each of that model's endpoint pressures at fixed committed state. For held mode both waveform endpoints follow the trial; for linear mode the start is fixed. Missing analytic Jacobians use independent per-port finite differences. Assemble by summing into each incident junction pair, including repeated junction indices. This changes computational work from global perturbation of every domain to only locally incident domain solves. Sparse GMRES uses diagonal row preconditioning, reorthogonalized Arnoldi, and a true residual check; it is not a distributed solver. Parallel model evaluation is opt-in; deterministic reduction uses model order. A converged zero residual alone still does not establish uniqueness of the pressure gauge.

Linear ramps preserve an integrated mass balance, but matching integrated flux alone does not establish pointwise flux continuity or higher-order convergence for arbitrary native integrators. RCR ramp uses the exact solution of its linear ODE and integrated pressure; the linear tube uses midpoint boundary pressure with first-order interior upwind flux. For native RK4 0D, held pressure remains the supported method. Step doubling controls only accepted pressure and integrated volume errors, comparing one macro step with two half steps from identical initial states.

The native-domain adapter takes signed integrated volumes in native orientation, with a required explicit sign per port. Pressure-work is optional and is oriented consistently with the native volume; the adapter does not synthesize waveform work. At a 3D surface outward unit normal n, prescribed normal pressure traction is -p*n; full traction, total pressure, moving-domain relative volume flux, wall velocity and geometric conservation must be handled by the actual CFD/FSI kernel. In ALE, flux must follow the discrete continuity equation and use the appropriate relative velocity on moving coupling surfaces. A 3D backend must not be marked accepted until native traction/flux/work and rollback are independently verified.

Persistent checkpoint format EONCOUPLE 1 stores the common time, exact ordered junction endpoints, accepted pressures, and a versioned opaque state/configuration record per model. All records are parsed and restored into cloned models before publication. Unsupported native models fail closed. Reference case schema EONCASE 1 is intentionally limited to the supplied closed-loop configuration. No arbitrary network configuration or cross-version state migration is claimed.
