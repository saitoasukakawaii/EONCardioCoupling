# VAL-10c4b5 — local vessel balances

The paired FV audit reports separate volume and energy budgets for each
of the seven vessels. All volumes are in m³ and energy terms in joules.
A vessel's start and end inventory use the accepted area fields and the
registered uniform cell length. Signed axial flow is positive from the
start node to the terminal node. Compute each window residual as
ΔV − Δt (Qin − Qout), including internal junction faces. Integrate
cellwise area differences before summing to reduce cancellation.
The cumulative residual sums the signed window errors. A separate
endpoint residual checks final minus initial inventory against integrated
net flow. Reverse inlet and outlet volumes are positive
magnitudes accumulated only during negative axial flow.

Each accepted window and each contiguous block, including the complete
beat, must satisfy the existing 2e-15 m³ inventory tolerance. The receipt
retains the signed cumulative error, sum of absolute window errors and
peak location. Phase boundaries must have exactly matching inventory.
Cellwise absolute acceptance corrections accumulate before spatial or
temporal cancellation and use the existing 2e-7 J diagnostic bound.
Per-vessel storage changes are compared with independently integrated
kinetic and wall changes. The vessel totals are also reconciled against
the network ledger. These accounting checks do not bound discretization
error relative to the continuum solution.

The seventh short fault control adds 2.4e-15 m³ to the aorta and removes
the same amount from artery1 at the final accepted endpoint. Both are
in domain 5. The control requires failure specifically at the local
volume check. Run the focused controls using
`python3 validation/test_complex_vessel_balance.py` with the #90 audit
module available as in the diagnostic workflow.

The short CI run also recomputes inventories using 50-digit arithmetic on
the parsed binary64 inputs. This independent check compares the signed,
absolute, peak and reverse transport summaries with a 32-ulp roundoff
allowance based on local transport and cell changes. This numerical
precision check is separate from the physical volume tolerance.
