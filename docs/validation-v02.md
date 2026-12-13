# v0.2 local validation record

Core build: GCC 14.2, C++17, Release, no external numerical dependencies. The modified paths were rebuilt and the four CTest targets were executed. AddressSanitizer and UndefinedBehaviorSanitizer builds also exercised the suite. Reference baseline tests (8 groups) and extended tests (5 groups) pass. The linked 0D tests are separate from the standalone suite and run with the pinned upstream dependency in CI.

## Independent reference evidence

- RC ramp at T=0.4 s: endpoint chamber pressure absolute errors 1.86925e-4, 1.17005e-5, 7.31558e-7 Pa for 10/20/40 steps against the closed-form continuous series-R/RC ODE. This is a special smooth linear case; no general fourth-order claim. Ramp volume balance and analytic derivative agree with independent finite differences.
- 24-junction connected reference system: dense and GMRES accepted pressures agree within 1e-5 Pa; analytic versus all finite-difference solutions also agree within 1e-5 Pa. Model-trial counts 140 (analytic where available) vs 164 (all FD); GMRES iterations 6. Not a large-HPC speedup measurement.
- Checkpoint replay: 10+10 step RC continuation yields exactly equal stored pressures and exchanged volumes on the same build. Wrong topology is rejected transactionally. Adaptive step doubling accepts exactly the two-half-step trajectory.
- Closed loop: 3 s, 3000 steps, no external reservoirs. `validation/closed_loop.csv` contains pressure, signed volumes, chamber absolute storage, tube storage changes. `tools/verify_closed_loop.py` computes volume conservation from CSV, never imports the production kernel. `validation/closed_loop.json` stores the measured tolerances and maxima. The installed CMake target exports core dependencies. On Python-enabled builds CTest invokes the independent verifier.

## Literature benchmark registry (NOT reproduced)

1. Boileau et al. (2015), *A benchmark study of numerical schemes for one-dimensional arterial blood flow modelling*, doi:10.1002/cnm.2732. Public inputs and solutions: https://doi.org/10.6084/m9.figshare.1586944. Future tests: single-vessel propagation, networks and terminal-load waveforms with native 1D solver. Retrieve source data, preserve dataset checksum and provenance, match tube law, pressure reference and boundary model, then compare normalized waveform L2 error, extrema and phase. No literature waveform is generated or fitted in this release.
2. Müller & Toro (2014), *A global multiscale mathematical model for the human circulation with emphasis on the venous system*, Int J Numer Meth Biomed Eng 30:681–725. Future benchmark for closed arterial/venous coupling. Source waveform and native solver are required before claiming reproduction.

## Remote qualification and remaining gates

GitHub Actions [run 49109009872](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49109009872)
qualified commit `385f6ca179ae1420dcc902dfc2dec922874c14b2`: all four jobs (Linux, Windows, macOS,
and native EONCardio0D at pinned commit `01d285332ca03dda19558f3aeb7b230e3ce13f57`) completed successfully.
The linked suite covers the standalone 0D adapter plus a closed loop with upstream atria, ventricles,
pulmonary and peripheral circulation coupled to reference linear artery and vein. Both backward Euler
and RK4 are tested. No clinical calibration or real nonlinear 1D validation follows from this result.

The user's complete native 1D snapshot `6e477b82e2cadd73bf8e9661c3116ebfa515a650` was recovered locally.
The optional `Cardio1DAdapter` source passes GCC C++20 syntax checking against its patched native headers.
The patch dry-run succeeds against the unmodified source; the upstream port-only suite passes 4/4 tests
(port, vein, multiport, exchange). Full native CMake configure fails on absent Eigen3 development package;
yaml-cpp/FFTW development packages are also unavailable. Therefore the actual nonlinear-network link,
deep-clone replay, pressure-coupled artery/vein and native 0D–1D closed-loop runtime acceptance are open.
The provided `test_cardio1d_adapter` is an executable test specification, not a passed test. No full
production 1D or 3D adapter acceptance, native-field restart, or published waveform reproduction is claimed.
