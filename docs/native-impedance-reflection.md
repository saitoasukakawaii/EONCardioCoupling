# COUPLE-VAL-05: RCR impedance and reflected wave verification

Two deliberately distinct verification paths use the same matched source, arterial geometry and RCR ratio. The first uses the dependency-free LinearTube and Windkessel as an exact discrete control. The second uses the real pinned EONCardio0D and EONCardio1D native solvers; the 1D wall is uniform, elastic, inviscid (mu=0), with small 80 Pa sinusoidal forcing about 10000 Pa. This is not a physiological or published waveform benchmark.

The radius is 0.003 m, length 0.09375 m, density 1060 kg/m3. Linear control: c=4 m/s, 48 cells and dt=1/2048 s, exact CFL one characteristic propagation. Native: E=700000 Pa, h=0.0003 m, sigma=0.5, 24 cells and dt=1/8192 s. From the pinned wall law beta=E*h/(R*(1-sigma^2)), p-Pd=beta*(sqrt(A/A0)-1), c0=sqrt(beta/(2*rho)). Require every native macro-window to use exactly one FV substep with dt < 0.65*maxDt; native 0D uses one BE step. The actual native kernel is nonlinear; the reference is its lossless small-signal linearization, not an exact nonlinear solution.

For each path use 16 and 32 Hz, eight warm-up periods and two recorded periods, with identical time-grid indices, no fitted phase. The four runs total 9600 windows. The control phase delay is nontrivial at both frequencies (135 and 270 degrees before wrapping). Set Z0=rho*c/A0, Rp=0.6*Z0, Rd=1.4*Z0, Rd*C=1/32 s. The upstream matched Thevenin source has series impedance Z0 and prescribed pressure 10000+80*sin(2*pi*f*t) Pa. All port volumes are integrated and positive into their own domain.

## Independent frequency-domain oracle

With exp(i*omega*t) convention and paired right-endpoint pressure/average held-step exchange:

    Z_cont = Rp + Rd/(1+i*omega*Rd*C)
    Z_BE = Rp + 1/(1/Rd+C*(1-exp(-i*omega*dt))/dt)
    Gamma_BE = (Z_BE-Z0)/(Z_BE+Z0)
    F = (P+Z0*Q)/2
    B = (P-Z0*Q)/2
    D = exp(-i*omega*L/c)

Subtract the baseline from P; Q is forward axial flow, so Q at the distal tube port is NEGATIVE of its inward signed volume divided by dt. The auditor computes complex harmonics on the last two complete periods, checks the periods against each other and compares distal P/Q, B_out/F_out, F_out/F_in, B_in/B_out and F_in/(source/2). Forward and reflected transfer are compared separately; the matched source removes artificial re-reflection in the ideal linear model. Report real/imaginary parts, amplitude and wrapped phase. The BE impedance is not the continuous impedance; report both.

Predeclared limits:

| Metric | Exact linear control | Native small-signal |
|---|---:|---:|
| Relative complex BE impedance error | 1e-5 | 0.005 |
| Relative complex continuous impedance error | 0.04 | 0.015 |
| Absolute complex reflection error | 1e-5 | 0.005 |
| Forward transfer complex error | 1e-5 | 0.15 |
| Reverse transfer complex error | 1e-5 | 0.15 |
| Matched-source complex error | 1e-5 | 0.005 |
| Scaled last-two-period maximum difference | 1e-5 | 0.01 |

Complex error tests both amplitude and phase and must not be replaced by magnitude-only comparisons. Thresholds are prospective, not fitted to results. These are test-fixture acceptance limits, not production solver tolerance changes. The auditor additionally reconstructs BE storage pressure and port/reservoir exchange, source law, individual and global volume conservation at every window, and rejects incomplete, nonfinite, sign-inconsistent or unresolved harmonics. The analytic self-test uses a known complex discrete solution and rejects reversed distal flow.

```sh
cmake --build build-native --target test_linear_impedance_reflection test_native_impedance_reflection --parallel 2
ctest --test-dir build-native -R '^coupling_(linear|native)_impedance_(reflection|audit)$' --output-on-failure -V
python3 tools/verify_impedance_reflection.py --self-test
```

The targeted workflow preserves both CSVs and both SHA-256-bound audit reports. CTest automatically requires raw evidence before the Python audits when Python is available; without Python only the numerical generation runs, which is not validation. This stage verifies the bounded linearized wave/load response and actual native RCR integration, not viscous/viscoelastic propagation, nonlinear physiological waveform accuracy, arbitrary network reflections, time/space convergence, or clinical validity. Acceptance remains pending until actual CI and both independent audits pass.
