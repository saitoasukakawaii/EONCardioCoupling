# MONO-16g — transactional full-field commit ledger

Scope: in-process FullFieldCoupler, stacked on MONO-16f. No change to
the native domain equations, exact A/B/C/D actions, or preconditioner.

For each junction j, let V_ki be the signed inward volume returned by
the accepted clone of domain k at port i, and J(k,i) its junction.
The final commit gate is

    B_j = sum_{J(k,i)=j} V_ki
    M_j = sum_{J(k,i)=j} abs(V_ki)
    abs(B_j) <= h * abs_flow_tol + rel_flow_tol * M_j.

The trial Newton evaluation is still required to converge. Each
accepted port is independently checked against its trial receipt using
the existing receipt consistency tolerance. That tolerance alone does
not guarantee the requested junction balance, especially at strict
tolerances or when many port discrepancies accumulate with one sign.

Collect all returned exchanges, validate their shape, finiteness,
receipt consistency and accepted clocks; then audit the actual junction
ledger. Any failure throws TrialFailure for the balance violation and
discards all clones without advancing the owned model states, pressure
or clock. The report records actual accepted port exchanges and their
junction sums, rather than the trial residual ledger. The reported
internal residual remains the converged trial equation residual.

Regression in test_full_field.cpp:
- two one-port test domains return exactly balanced trial volumes;
- one clone adds 5e-17 m^3 to its accepted receipt, within the per-port
  consistency tolerance;
- strict absolute junction tolerance 1e-18 m^3 rejects the commit and
  preserves both domain clocks, global clock and pressure;
- relaxed tolerance 1e-15 m^3 permits it and reports the actual nonzero
  signed balance and accepted receipts.

This is a contract/regression test, not a new physiological validation.
Remote compilation and execution are pending CI.
