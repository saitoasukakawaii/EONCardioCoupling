# COUPLE-VAL-08e3b2a: simultaneous arterial/venous FV ledger

This opt-in extension is a prerequisite for full-beat native FV energy
qualification. Apply the pinned state, single-vessel ledger and multivessel
ledger overlays in that order to EONCardio1D 2515d1f1d9487499c12ac8f14ae8bebbd9868ba6.

The extension permits multiple disconnected uniform elastic vessels in one
serial native single-step pressure-controlled trial. It checks each vessel
has exactly one inlet and outlet among the external ports, identifies scratch
receipts by actual vessel identity, captures each before workspace reuse,
and emits them in committedFields() order independent of the reconstruction
bin and command order. Internal junctions, multistep windows, parallel
execution, viscoelasticity, pressurization, terminal resistance and nonuniform
material/geometry remain unqualified. Ordinary trialStep/trialWindow paths
are unchanged; this diagnostic path must not be used as a replacement solver.

The new native test advances a co-resident artery and vein coupled to four
independent BE RCR models, for eight common accepted time windows. It
replays the actual accepted pressures on a separate native clone with reversed
command order, checks vessel/port identity, predecessor and exact committed
A/Q parity, volume and pressure-work parity, rejection of an unsupported
outflow command without accepted-state mutation, rollback and no receipt in
an ordinary trial. Evidence is grouped by artery and vein and uses the
existing independent FV audit unchanged, including its fault injections
and all original numerical tolerances. The new CI compiles and executes only
this new target in its dedicated build, with the raw CSV and audit archived.

The patch's hunks were reconstructed and matched on the pinned upstream
sources after the prior two overlays. Compilation and actual native runtime
acceptance remain pending CI. No full-beat closure, entropy stability,
internal junction or physiological qualification is claimed.

Next: capture both vessels on every accepted full-field cardiac window,
bind the FV and 0D ledgers to the same time grid and accepted trajectory,
and independently report cumulative storage change, physical boundary
pressure/kinetic transport, sampled friction, reconstruction defect, source
quadrature difference, signed interface pressure work and cumulative
residuals. Do not substitute a static pressure-work budget for total FV
mechanical energy transport.
