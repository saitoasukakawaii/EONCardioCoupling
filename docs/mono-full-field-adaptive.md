# MONO-16i — transactional full-field adaptive macro windows

Compare one full macro-window to two half windows, all on deep clones of
the identical accepted history. Error = maximum of separate normalized
endpoint pressure, integrated port exchange and backend physical field
differences. Field observables must have a stable layout independent of
substep count. Use positive accepted-state reference scales and component
absolute+relative tolerances. The native 0D backend reports p/v/q, and
the native 1D backend reports each vessel's endpoint A/Q, scaled by the
initial accepted area and one m/s velocity unit. Previous-substep history
is not a common-time observable and is not compared. Unsupported backends
fail closed.

Accept only the two-half trajectory after checking the aggregate actual
junction ledger; otherwise discard clones and halve h subject to min_h
and max_retries. No formal order or Richardson extrapolation assumption,
no guarantee of local error in omitted auxiliary history, no embedded
integrator. Each half independently satisfies the nonlinear full-field
and accepted exchange gates. Report includes separate first/second half
field layouts, midpoint, aggregate exchanges, error components, and
iteration counts for the successful three-solve attempt. Rejected attempt
work is not included. One call returns one accepted macro window.

Regression: a nonlinear storage fixture isolates the field error gate,
verifies independent step-doubling estimate, rejection rollback, and
two-half trajectory parity; native elastic and viscoelastic 0D–1D
continuation compares accepted payloads to explicit half-step calls.
CI pending.
