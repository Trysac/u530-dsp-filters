# dsp-filters

Biquad filters (Audio EQ Cookbook), a parametric equalizer with coefficient ramps and a polyphase windowed-sinc resampler for audio, in C++20 with no dependencies. Filter code copied from forums often produces clicks, unstable coefficients or a wrong gain without any test showing it; this library computes the designs from the standard formulas and checks their frequency response in its tests.

## Installation

The package is not published. Add the repository as a CMake subdirectory (or clone it) and link the target `trysac::dsp_filters`.

## Usage

```cpp
#include <array>
#include <iostream>
#include <trysac/dsp_filters/filters.hpp>

int main() {
  namespace df = trysac::dsp_filters;
  const df::Coefficients c = df::Biquad::lowpass(48000, 1000, 0.7071);
  std::cout << df::magnitude_db(c, 1000, 48000) << " dB\n";
  df::Biquad filter(c);
  std::array<float, 4> block{1.0F, 0.0F, 0.0F, 0.0F};
  filter.process(block);
}
```

## API

- `Biquad`: static designs `lowpass`, `highpass`, `bandpass`, `notch`, `allpass`, `peaking`, `low_shelf`, `high_shelf` returning `Coefficients` (normalized by a0). `process(std::span<float>)` filters in place; `process_sample`, `set_coefficients`, `coefficients`, `reset`, `z1`, `z2` are also available. The constructor from `Coefficients` throws if the coefficients are not finite and stable.
- `is_stable(const Coefficients&)` and `magnitude_db(const Coefficients&, frequency, sample_rate)`.
- `Equalizer(max_bands, ramp_samples)`: `set_band(index, target)` moves the band to new coefficients linearly over `ramp_samples`; `process` runs the bands in series.
- `Resampler(in_rate, out_rate)`: `process(std::span<const float>)` returns the new output samples and keeps the input history between calls; `reset()`, `numerator()` and `denominator()` (reduced ratio), `latency()` in input samples, `output_count(n)`.
- `FilterError`: derives from `std::invalid_argument`; `code()` returns a stable identifier such as `invalid_frequency`, `invalid_sample_rate`, `invalid_q`, `invalid_gain`, `invalid_coefficients`, `invalid_band`, `invalid_ratio` or `input_too_large`.

Limits: frequency must be above 0 and below half the sample rate; q must be positive; gain must be within 100 dB; 1 to 64 bands; reduced resampler factors up to 4096; input blocks up to 4194304 samples per `process` call.

See [docs/SECURITY.md](docs/SECURITY.md) for the threat model.

## How to verify

```
cmake -P scripts/configure.cmake
cmake -P scripts/check.cmake
```

The timing comparison is a test tagged `[.benchmark]` that prints numbers and asserts none. No timing is quoted here.

## Out of scope

Reading audio files, plugin formats, FFT and SIMD.
