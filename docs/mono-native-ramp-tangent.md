# MONO-10f: native adaptive midpoint ramp sensitivity

The opt-in single-vessel tangent now supports linear pressure waveforms.
The native transaction advances the same midpoint-sampled subwindows as
the existing adapter (.9 times CFL fraction); the default non-tangent
adapter path is unchanged. Endpoint pressure columns include both the
explicit interpolation weight and the derivative of the state-dependent
midpoint clock. The final macro endpoint remains fixed. Held pressure
and a flat linear ramp remain distinct derivative contracts.

Return the accumulated signed volume and pressure-work derivatives, as
well as cell area, flow and previous-area derivatives. A native shadow
mismatch or nonsmooth active branch still clears the multi-step
receipt; the physical native trial remains authoritative. One-step
ramps retain the exact characteristic half-weight fallback. All
commands and state modifications remain transactional. The legacy
checkpoint schema is unchanged.

Tests compare the opt-in ramp against the existing default midpoint
primal (including checkpoint parity) and compare each endpoint column
with two-resolution centered complete native replays. Cases include
arterial/venous, elastic/viscoelastic and flat/non-flat ramps, unordered
endpoint commands, work, history and state derivative receipts. CI
pending. Multi-vessel junction derivative propagation remains separate.
