# Architecture

One public header, `include/trysac/dsp_filters/filters.hpp`, and one implementation, `src/filters.cpp`.

- `Biquad` computes Audio EQ Cookbook coefficients normalized by a0 and filters in transposed direct form II with double state. State values whose magnitude is below 1e-30 are set to zero, so silence does not stay in subnormal numbers.
- `magnitude_db` evaluates H(e^jw) with complex arithmetic.
- `Equalizer` runs bands in series. `set_band` interpolates linearly between coefficient sets over `ramp_samples`. If an interpolated set is not stable, the band jumps to its target and the ramp ends.
- `Resampler` reduces in/out rates by their gcd and uses one Blackman-Harris windowed-sinc prototype with cutoff 0.45 of the lower rate. It evaluates only the taps needed for each output (polyphase) and keeps only the input history it needs.
- Limits: reduced factors up to 4096, blocks up to 4194304 samples, 1 to 64 bands, gain within 100 dB. All errors are `FilterError` with a stable `code()`.
