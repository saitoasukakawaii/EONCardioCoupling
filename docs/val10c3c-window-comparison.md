# VAL-10c3c — paired comparison at every accepted window

The 40 phase samples can hide a transient difference that vanishes at a
phase boundary. The energy audit now checks the two accepted trajectories
before averaging, using the same channel tolerances as the periodic audit.
The check covers 126 endpoint state channels, 10 shared junction pressures
and 21 signed port flows on the registered synthetic network. Flow means
inward exchanged volume divided by the represented window duration.

For channel k with full value x and reduced value y, the scaled difference
is |x − y| / (atol[k] + 0.001 max(|x|, |y|)). A value above one fails the
audit. One failed channel cannot be offset by other channels or later steps.
Failure diagnostics give phase, local window, time, channel, both values
and scaled error. The original phase, restart and conservation checks remain.

The paired_windows section records maxima by phase and channel group,
global worst location, comparison counts, and the time-weighted RMS of
scaled errors per group. Each channel within a group has equal weight.
Cumulative absolute port volume differences sum |Vfull − Vreduced| over
windows per port in m³. The RMS and volume summaries are diagnostics.

The offline replay audit rebuilds this summary from retained data using
global port row numbers and phase-local state indices. It requires equality
with the live audit summary. Both use the same comparison code. A short
control exercises the data path only. Whole-beat acceptance requires all
40 phases and both upstream qualification receipts.

Run the focused tests with `python3 validation/test_complex_pair.py`.
