# MULTISCALE-GUI initial native path
Experimental, fail-closed, not a physiological validation claim. The graph compiler uses explicit endpoint IDs and SI for 1D, native mmHg/mL/s for 0D. Connected same-dimensional domains are compiled together; mixed junctions become native pressure ports. Simple compliance and Liang atrial/ventricular storage may connect directly through the pressure-driven storage adapter; arbitrary cardiac mechanics and direct fixed-pressure 1D boundaries are not implemented. The native BE comparison and mixed direct-storage case must pass CI before acceptance. No hidden R or artificial compliance is inserted.
    
```sh
python3 tests/test_multiscale_graph.py
python3 tools/multiscale_graph.py examples/multiscale/artery.eon --out manifest.json
build/eon-multiscale manifest.json output
python3 tests/audit_multiscale_gui.py output
```
    
Build using both native upstream source directories (full 0D parser, not numeric-only). The native workflow pins the existing 0D adapter baseline and the newer 1D upstream with clone/restore. Use only after CI qualification. Version 2 currently supports Pressure, C, Chamber, R, RL, Valve, RCR, explicit Junction, elastic constant-radius and tapered 1D vessels. Native pure-1D junction degree restrictions are enforced; graph edges do not impose nonnegative flow. 1D fields expose actual A, Q, cell centers and native static wall-law pressure through EONCardio1D PR #10. Viscoelastic pressure remains unsupported. Results must have complete.json and a successful process exit. No fallback reference tube. Qualification now includes synthetic open artery, tapered bifurcation/RCR, short four-chamber 0D/1D arterial/venous closed-loop graph fixtures, and direct compliance-to-artery coupling; none are literature reproductions. The GUI provides restricted v1 migration and native tree import. Viscoelastic interior pressure, physiological validation and integrated distribution remain pending.

Network1D encapsulates a native tree with explicitly external terminal nodes. The compiler expands it before same-dimension partition; external ports are n<node-id>. The supported import subset includes elastic uniform and explicitly balanced tapered arteries and veins, with explicit geometry/material parameters; rejects unrecognized physics, native internal/external boundary mismatches, and incompatible global blood/time settings. No native data or physics is silently discarded. The tree import graph unit test is added; runtime qualification pending.

## Acceptance boundary

GUI-01–18: implemented for the supported module subset; exact candidate build and integrated numerical/browser CI required. GUI-19: synthetic regression fixtures are included, not published waveform reproductions or calibrated long-cycle validation. GUI-20: browser regression and CI workflow are included; integrated cross-platform installer and final release acceptance are not complete. No clinical-use claim.

## Graph-built long-cycle and encapsulated-network qualification

The native workflow now executes a two-vessel imported-tree graph and a 1.6 s (two complete 75 bpm beats) four-chamber/arterial/venous closed graph, retaining all accepted port exchanges and sampled P/Q/A and 0D state. The independent two-beat audit checks absolute time coverage, phase-matched sampling, both native vessel fields, positive chamber volumes, nonzero transport, no external supply, and cumulative closed-inventory drift. It reports chamber pressure/volume ranges and beat-to-beat differences without claiming a converged periodic orbit or literature agreement. These new exact-candidate runs are pending CI.

The ordinary native 1D adapter can now compile against upstream with committed-state APIs but without the optional MONO held-window tangent overlay; explicit unsupported tangent selection is rejected. The existing overlay CI continues to qualify analytic tangent support separately.
