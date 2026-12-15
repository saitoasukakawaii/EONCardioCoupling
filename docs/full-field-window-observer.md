# Observing accepted full-field windows

The optional final argument of `run_full_field_periodic` mirrors the
reduced driver's window observer. It receives the provisional endpoint
and the accepted step report. Beat, phase and nominal window indices start
at one for each call. Rejected attempts appear only in the accepted
report's `rejected_steps`. A limiter or retry can produce several accepted
steps with the same indices. Keep start and end times in every record.

```cpp
struct Sample {
    std::size_t beat, phase, window;
    double start_s, end_s, inward_m3;
};
std::vector<Sample> pending, committed;
auto result = run_full_field_periodic(c, controls, observe, options, {},
    [&](const PeriodicReport&) {
        committed.insert(committed.end(), pending.begin(), pending.end());
        pending.clear();
    },
    [&](const FullFieldCoupler&, const FullFieldReport& step,
        std::size_t beat, std::size_t phase, std::size_t window) {
        pending.push_back({beat, phase, window, step.start_s, step.end_s,
                           step.inward_volume_m3.at(0).at(0)});
    });
```

The example samples model 0, port 0. For a phase mean, divide the sum of
its signed volumes by the elapsed phase duration. An unweighted average
of step flow rates would bias phases with unequal steps.

Copy needed values during the call. Never retain references to the trial
or report. Discard pending samples if the run throws. A window observer
exception leaves the numerical state at the last completed beat. The
completed-beat observer runs after numerical commit, so a publication
failure there cannot undo the accepted beat. External writes are always
the caller's responsibility.
