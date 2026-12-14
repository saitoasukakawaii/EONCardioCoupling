# MONO-10i: native multi-junction merge and trifurcation qualification

This is a targeted qualification extension, not a change to the accepted
numerical kernel. The new six-vessel/five-terminal native network has an
actual two-parent merging node followed by a viscoelastic connector and
a three-daughter trifurcation. Both internal nodes exercise the native
resistance-adjusted junction law. Asymmetric geometry and non-rest
boundary histories avoid deliberate limiter and CFL ties.

Four fixtures cover arterial and collapsible venous material and held
and midpoint-ramp waveforms. Require native local implicit receipts
with the correct two junction degrees and differential mass balance.
Compare all external-pressure columns of cumulative exchange/work,
cell area, flow, previous-area history, differentiated inventory and
schedule counts with independent centered whole-window native replays.
Require nonzero reference response from an inlet to an outlet across
both internal junctions, same primal and checkpoint as the default
adapter, and transaction isolation. No tolerance is loosened on the
existing smaller fixtures. CI pending. This is a synthetic numerical
test, not physiological verification or large-network scaling.
