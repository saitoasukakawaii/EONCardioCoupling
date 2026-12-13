# FSI-COUPLE-03 — ALE face integration

This branch is stacked on the multiport branch at 257f2ca. Do not merge it before fixed-port and multiport validation.

For an outward-oriented P1 triangle in the current configuration, Q = A_vector dot mean(u), Q_mesh = A_vector dot mean(w), and Q_relative = A_vector dot mean(u-w). BE exchange volume is dt Q_relative. Pressure traction work delivered outward is p dt Q, not p dt Q_relative, when the mesh has normal motion. These are distinct quantities.

For a nondegenerate consistently oriented linear trajectory of the triangle's vertices, its signed area vector is quadratic in the normalized time, and the nodal mesh velocity is constant. Simpson quadrature of the area vector therefore integrates the swept volume exactly. This is a geometry diagnostic; it does not change BE's endpoint flux discretization or assert the native solver satisfies a discrete GCL. The face routine validates finite nondegenerate geometry and orientation at the endpoints and midpoint; it does not certify the absence of an intermediate tetrahedron inversion.

Standalone test: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror -Iinclude tests/test_ale_face.cpp -o test_ale_face && ./test_ale_face. Also compiled/run locally with ASan and UBSan. Analytic expanding fixed-normal triangle, translating material face with zero relative transport, pressure work distinct from relative transport, four-face swept-volume conservation, orientation reversal and invalid-input rejection passed. Swept-volume residual on the synthetic deforming tetrahedron: 8.32667e-17 m3. No physiological or native FSI acceptance follows from this result.
