# Testing

## Running

```sh
cmake -P scripts/check.cmake -- tests   # Catch2 tests under llvm-cov
cmake -P scripts/check.cmake            # every gate, as CI runs it
```

## Test file

All tests are in `tests/filters_test.cpp`, linked into one Catch2 executable. They cover:

- Biquad designs: lowpass and the other designs compared with the Audio EQ Cookbook formulas (`lowpass equals the Audio EQ Cookbook`, `other designs equal the cookbook`).
- Validation: invalid frequency, sample rate, Q and gain throw `FilterError` (`invalid parameters throw FilterError`, `a frequency of sample_rate / 2 or more throws`, `q <= 0 throws`).
- Response: `magnitude_db` of the lowpass is -3.01 dB at 1000 Hz; peaking filter gives +6 dB within 0.05 dB (`magnitude_db of the low-pass is -3.01`, `peaking +6 dB at 1000 Hz is 6 dB louder`).
- Streaming: one block equals ten smaller blocks (`one block equals ten smaller blocks`).
- Denormal flushing: tiny state values become zero (`tiny values become zero in the state`).
- Accessors and stability: `biquad accessors and validation`, and `stable_for_random_parameters`, which checks pole magnitudes for 1000 random designs with a fixed seed.
- Equalizer: ramp step size, pass-through and immediate mode, error cases, reaching the target after the ramp, and bounded output between extreme designs.
- Resampler: ratio reduction to 147/160, latency, sample count, signal-to-noise ratio over 80 dB, streaming equivalence, reset, other ratios, error cases, and `output_count` matching the actual output.
- `timing comparison prints numbers`, tagged `[.benchmark]`: prints timings of the biquad and a direct form I loop and asserts nothing.

## Policy

- Tests use only the public API and are deterministic: no network, no wall-clock assertions, fixed random seed.
- Line coverage of the library is measured by llvm-cov, and the gate enforces the configured threshold.
