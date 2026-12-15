# Resolving reverse flow within a phase

Use the extracted continuation and whole-beat FV artifacts from the same
trusted run. The second argument points at the replayed subdirectory
containing faces.csv and replay-qualification.json.

```sh
python3 validation/test_face_transport.py
python3 validation/face_transport.py retained fv/replayed > face-transport.json
python3 validation/face_transport.py short short/replayed --short > short-transport.json
```

The last command accepts only the eight-window control. It does not
qualify a whole beat. The analysis uses the accepted-state clock and
the replayed numerical face flux at both ends of all seven vessels,
including the three internal bifurcation faces. Flow is positive along
the vessel from start to terminal node at either end. Do not add adjacent
faces together to estimate cardiac output.

For each phase, accumulate positive and negative signed increments
separately as nonnegative volumes F and R. The phase mean alone exposes
only max(0, R − F) of reverse volume. The remaining min(F, R) is reported
as hidden_reverse_m3. The totals sum the phase results, preserving the
chosen sampling grid. Reverse duration sums only windows with negative
flow and does not interpolate a reversal time.

The comparison also integrates the absolute difference between full and
reduced flow rates using the actual duration of each accepted window.
Opposite errors cannot cancel in this metric. The report checks net and
reverse volumes against every phase and total vessel budget, matches
flux and state digests, and rejects missing or duplicated faces. It adds
no new equivalence threshold and does not replace the FV energy audit.
