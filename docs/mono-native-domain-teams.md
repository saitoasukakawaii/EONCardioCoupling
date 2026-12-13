# MONO-15b: native-domain team orchestration, first production interface

Construct DomainTeam collectively with a world communicator and a domain
color. Each rank constructs only its team's physical model, on
team.native() for a collective native backend. TeamCoupler holds that
model, local ports and junction IDs. Native trials and candidate
derivative construction run collectively within each team; all teams
vote before advancing to the next outer phase. Only team leaders enter
the distributed ReducedOperator PETSc solve, with one condensed port
action per domain. Return corrections in local port order and broadcast
within each team. No outer MatShell callbacks invoke native collective
field solves; no replicated global pressure vector is required.
Nonlinear residual and magnitude vectors are distributed on leaders.
Validate shared initial pressures, topology, scalar options and
identical local commands/receipts. All accepted model states are swapped
only after global convergence. Failure during a trial or line search
leaves accepted state/time/pressure unchanged.

The first API implements held/linear waveform controls, native candidate
or accepted-state analytic Jacobians, local FD fallback, Jacobi outer
PC, strict linear residual and transactional nonlinear line search.
It does not provide arbitrary async MPI failure recovery inside backend
collectives, team checkpoint/repartition, distributed block Schur,
nested physical solver forcing or unreduced monolithic field Newton.
Synthetic collective-model tests exercise 2/4 ranks and a remote team
failure. The native qualification launches four ranks with separate 0D,
1D and two-rank FSI teams and three leader ranks; a dense all-FD reference
runs on the FSI team with the same mesh partition. Independent audit
checks all junction pressures and six signed volumes across four windows.
CI pending.

The linear absolute tolerance is 1% of the physical absolute flow tolerance times the accepted candidate interval, guarding cancellation near equilibrium while preserving the independent nonlinear conservation test.
