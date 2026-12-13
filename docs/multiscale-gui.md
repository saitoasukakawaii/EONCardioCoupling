# MULTISCALE-GUI initial native path
Experimental, fail-closed, not a physiological validation claim. The graph compiler uses explicit endpoint IDs and SI for 1D, native mmHg/mL/s for 0D. Connected same-dimensional domains are compiled together; mixed junctions become native pressure ports. An explicit physical branch is required between dynamic 0D storage and a 1D terminal until a dynamic-node adapter is independently qualified. No hidden R or artificial compliance is inserted.
    
```sh
python3 tests/test_multiscale_graph.py
python3 tools/multiscale_graph.py examples/multiscale/artery.eon --out manifest.json
build/eon-multiscale manifest.json output
python3 tests/audit_multiscale_gui.py output
```
    
Build using both native upstream source directories (full 0D parser, not numeric-only). The native workflow pins the existing 0D adapter baseline and the newer 1D upstream with clone/restore. Use only after CI qualification. Version 2 currently supports Pressure, C, Chamber, R, RL, Valve, RCR, explicit Junction, elastic constant-radius and tapered 1D vessels. Native pure-1D junction degree restrictions are enforced; graph edges do not impose nonnegative flow. 1D fields expose actual A, Q, cell centers and native static wall-law pressure through EONCardio1D PR #10. Viscoelastic pressure remains unsupported. Results must have complete.json and a successful process exit. No fallback reference tube. Qualification now includes synthetic open artery, tapered bifurcation/RCR, and short four-chamber 0D/1D arterial/venous closed-loop graph fixtures; none are literature reproductions. mixed v1 migration, imported vascular trees, dynamic storage interfaces, viscoelastic interior pressure, physiological validation and distribution remain pending.

Network1D encapsulates a native tree with explicitly external terminal nodes. The compiler expands it before same-dimension partition; external ports are n<node-id>. The supported import subset includes elastic uniform and explicitly balanced tapered arteries and veins, with explicit geometry/material parameters; rejects unrecognized physics, native internal/external boundary mismatches, and incompatible global blood/time settings. No native data or physics is silently discarded. The tree import graph unit test is added; runtime qualification pending.
