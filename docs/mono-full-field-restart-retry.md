# MONO-16h — full-field restart and recoverable-window retry

Adds a versioned `EONFULLFIELD 1` checkpoint to the in-process simultaneous
Newton coupler. The outer payload records accepted time, junction names and
pressures, ordered endpoints, and each backend's complete checkpoint. It
is distinct from the condensed EONCOUPLE format. Load validates topology
and restores only deep clones, checks domain port counts and clocks, and
commits only after the complete input has been parsed. Model-specific
configuration compatibility remains the backend's responsibility.
Unsupported serialization fails closed. The caller is responsible for
atomic file publication (temporary file + rename). Solver options are
supplied separately when stepping after restart.

`clone()` duplicates accepted states, topology and pressures.
`step_with_retry(h,min_h,options,max_retries)` catches only TrialFailure,
halves the requested macro-window with a lower bound, and returns one
accepted step. The report records rejected_steps. A retry constructs a
fresh field layout on the same accepted state; this is not adaptive error
control or a guarantee of recovering unsupported physics. If every attempt
fails, no accepted state changes.

Tests exercise restart continuation, clone, wrong topology/configuration/time,
truncation, trailing data, unsupported serialization, accepted retry parity,
exhausted retry rollback and native elastic/viscoelastic 0D-1D restart.
Native equations, exact operator and PETSc PC are unchanged. Remote CI
required before merge. No FSI or distributed full-field capability added.
