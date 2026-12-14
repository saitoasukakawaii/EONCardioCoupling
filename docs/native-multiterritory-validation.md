# COUPLE-VAL-06: native multi-territory heart–artery–bed–vein closed loop

Extend the confirmed synthetic single-territory native loop, without repeating that original fixture. Use the existing biventricular native 0D heart including the four ideal valves and 0D pulmonary branch; a native arterial tree (aorta and two daughters); two distinct native 0D compliant peripheral beds; and two native 1D elastic veins. The veins join at a three-port massless coupling junction feeding the heart. There are four solver domains, five native vessels, 84 FV cells, seven native terminal ports and six coupling junctions. The arterial bifurcation is inside the actual native 1D network, not three uncoupled tubes.

The peripheral regions have nominal parallel conductance/compliance shares 0.6/0.4, constructed by scaling the prior verified bed resistance, elastance and volumes. Their blood volume, flow partition and waveforms are outputs, not fixed target fractions. These are synthetic territories, not a digitized anatomical whole-body network or physiological calibration.

Run one 0.8 s cardiac period on 2000 indexed macro intervals, with bounded transactional retries and no endpoint overshoot. Check the common clock in every native domain. Restore the full mixed state into an independently initialized network at mid-beat and repeat the next accepted interval exactly.

## Independent acceptance

Every accepted interval exports actual domain inventories before and after, all 13 signed port exchanges, six interface pressures, external ledgers and ventricular pressures/volumes. Forty synchronized phase snapshots plus the initial state export each native FV cell area and axial flow. Independent Python code reconstructs all six junction residuals, including the three-port return; each of the four domain balances; total closed-system inventory and absence of unregistered external sources. It integrates the raw cell areas with the original geometry to reconstruct total FV inventory and, separately, the arterial tree and each venous inventory at every phase.

For region i, the independently reconstructed change in native venous plus 0D bed storage must equal cumulative arterial inflow minus venous return. Net cardiac and both regional arterial/venous transports must be positive, and ventricular volume must vary over the beat. Report the actual arterial and venous split fractions and ventricular pressure/volume excursions; do not enforce arbitrary physiological target values.

Predeclared limits: local domain and junction residual 1e-12 m3; whole-system drift 1e-10 m3; raw cell inventory 2e-12 m3; accumulated arterial, venous and regional balances 1e-10 m3; unregistered external volume exactly zero. No production tolerances are changed. SHA-256 binds both raw CSVs to the audit report. Arithmetic self-tests check a constructed consistent ledger, corrupt venous merge sign and truncated field evidence.

```sh
cmake --build build-native --target test_native_multiterritory --parallel 2
ctest --test-dir build-native -R '^coupling_native_multiterritory$' --output-on-failure -V
python3 tools/verify_native_multiterritory.py --self-test
python3 tools/verify_native_multiterritory.py build-native/native_multiterritory_ledger.csv build-native/native_multiterritory_fields.csv build-native/native_multiterritory_audit.json
```

The separate targeted native workflow uploads raw CSVs and audit JSON even on failure where available. Actual CI and independent audit must pass before qualification. This one-beat test does not establish periodic steady state, anatomical whole-body accuracy, human physiology, nonlinear full-field valve coupling, or published waveform reproduction; those remain separate acceptance gates.
