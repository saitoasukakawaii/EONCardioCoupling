# VAL-09h7 — exact native BE pressure-port iterate

The original B3 external coupling campaign in PR #74 compiled successfully,
but all five refinements failed at terminal_2 before completing the first
beat. Archive ID 16747742085, source run 49273332580, SHA-256
3993ba85a4ae0415a32552732d4bf2dfe1cf7e22e51790bc8b07b635725e5f1c.
The raw artifact was downloaded and its SHA-256 verified independently.
The committed diagnostic receipt binds the partial per-level ledgers and
logs, records their accepted-window counts, and independently evaluates
the last-window linear BE RCR response. It does not promote these failed
runs to a pass.

All accepted native 0D exchanges are exactly zero, while the reported
last terminal pressures are approximately 1.06e-6 to 1.33e-6 Pa
(7.98e-9 to 9.98e-9 mmHg), just below the pinned native BE Newton
absolute threshold of 1e-8. For the original B3 RCR, use Rp=11752000
Pa s/m3, Rd=111670000 Pa s/m3, C=1.0163e-8 m3/Pa, distal pressure zero:

    pc_new = (C*pc_old + h*p/Rp)/(C + h*(1/Rp+1/Rd))
    v_in = h*(p-pc_new)/Rp

The independent last-window expected inward flow is 9.05e-14 to
1.13e-13 m3/s, not zero. The last accepted step/CFL ratios range
from 0.0132 to 0.2192. The actual failed trial state was not archived;
therefore the precise final line-search trajectory cannot be recovered.
These observations are consistent with a pressure-port deadband rather
than simply a coarse time step.

In the exact pinned EONCardio0D src/network.cpp, Network::solve starts
with y=old, stamps branch flows from y.p, then checks an absolute norm
over storage/flow equations and the pressure boundary equation
u.pext-y.p[i]. For sufficiently small commands, the boundary equation
alone can pass before the requested pressure is ever applied. The BE
pressure DOF of a prescribed-pressure port is algebraic, not a time
integration history variable. The adapter now sets each local candidate
old.p pressure-port entry to the exact current substep command before
the native BE call. The accepted old.v and old.q, time, configuration
and all dynamic state history are unchanged. The RK4 path is unchanged.
The update does not replace the native 0D solver, change pressure/flow
acceptance thresholds or invent a pressure bias.

New targeted regression in test_cardio0d_adapter.cpp tests the original
RCR coefficients with positive and negative micro-Pascal commands, the
four-substep ramp, and a small-pressure coupled interface root against
the independent scalar BE solution. The existing indexed-schedule
native replay uses the same explicitly prescribed BE pressure
initialization so that its bit-for-bit schedule check still has meaning.
The small test is not a published B3 trajectory. Production adapter
changes require relevant native regression; existing B2/B4 jobs are not
cancelled or duplicated by this change. After the affected tests pass,
rerun only B3's failed levels at the original registered physical
parameters, grids and acceptance limits. Any newly discovered failure
remains failed until independently verified.
