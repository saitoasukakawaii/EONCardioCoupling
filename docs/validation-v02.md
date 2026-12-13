# v0.2 local validation record

Core build: GCC 14.2, C++17, Release, no external numerical dependencies. The modified paths were rebuilt and the four CTest targets were executed. AddressSanitizer and UndefinedBehaviorSanitizer builds also exercised the suite. Reference baseline tests (8 groups) and extended tests (5 groups) pass. The linked 0D test is excluded from the standalone suite until the pinned upstream dependency is available.

## Independent reference evidence

- RC ramp at T=0.4 s: endpoint chamber pressure absolute errors 1.86925e-4, 1.17005e-5, 7.31558e-7 Pa for 10/20/40 steps against the closed-form continuous series-R/RC ODE. This is a special smooth linear case; no general fourth-order claim. Ramp volume balance and analytic derivative agree with independent finite differences.
- 24-junction connected reference system: dense and GMRES accepted pressures agree within 1e-5 Pa; analytic versus all finite-difference solutions also agree within 1e-5 Pa. Model-trial counts 140 (analytic where available) vs 164 (all FD); GMRES iterations 6. Not a large-HPC speedup measurement.
- Checkpoint replay: 10+10 step RC continuation yields exactly equal stored pressures and exchanged volumes on the same build. Wrong topology is rejected transactionally. Adaptive step doubling accepts exactly the two-half-step trajectory.
- Closed loop: 3 s, 3000 steps, no external reservoirs. `validation/closed_loop.csv` contains pressure, signed volumes, chamber absolute storage, tube storage changes. `tools/verify_closed_loop.py` computes volume conservation from CSV, never imports the production kernel. `validation/closed_loop.json` stores the measured tolerances and maxima. The installed CMake target exports core dependencies. On Python-enabled builds CTest invokes the independent verifier.

## Literature benchmark registry (NOT reproduced)

1. Boileau et al. (2015), *A benchmark study of numerical schemes for one-dimensional arterial blood flow modelling*, doi:10.1002/cnm.2732. Public inputs and solutions: https://doi.org/10.6084/m9.figshare.1586944. Future tests: single-vessel propagation, networks and terminal-load waveforms with native 1D solver. Retrieve source data, preserve dataset checksum and provenance, match tube law, pressure reference and boundary model, then compare normalized waveform L2 error, extrema and phase. No literature waveform is generated or fitted in this release.
2. Müller & Toro (2014), *A global multiscale mathematical model for the human circulation with emphasis on the venous system*, Int J Numer Meth Biomed Eng 30:681–725. Future benchmark for closed arterial/venous coupling. Source waveform and native solver are required before claiming reproduction.

## Open validation gates

The EONCardio0D adapter was inspected against commit 01d285332ca03dda19558f3aeb7b230e3ce13f57. Its linked test requires the upstream checkout and dependencies. At inspection the EONCardio1D main branch was README-only and its interface preview commit 639af84abff5e1f5f3a0676164decf246ce33fd1 contained algebra only. No production 1D/3D adapter or full physiological reproduction is accepted. All 3D checks are mock/contract checks only.
