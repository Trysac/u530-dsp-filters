# Security notes

## Threat model

`dsp-filters` is a pure library without I/O. Defended against:

- **Invalid parameters**: frequency, sample rate, Q, gain, band index, band count, rate ratios and input block size are checked; violations throw `FilterError` with a stable code. Unstable or non-finite coefficients are rejected by the constructor and by `Equalizer::set_band`.
- **Unstable filter state during coefficient changes**: `Equalizer` falls back to the target coefficients if an interpolated set is unstable.
- **Denormal slowdown**: state values below 1e-30 are flushed to zero.
- **Oversized input**: `Resampler::process` rejects blocks above 4194304 samples.

Not defended against:

- Resource exhaustion within the limits: `Equalizer` and `Resampler` allocate memory bounded by their parameters, and a caller can still choose large but accepted values.
- Non-finite sample values in the input: they are processed, not rejected.
- Concurrent use of one object from several threads: no synchronization is provided.

Supply chain, secrets and code quality are handled by the factory gates: the library uses only the standard library; vcpkg ports are pinned by `builtin-baseline`; OSV-Scanner and gitleaks run in the gates; clang-tidy and Semgrep rules run on the code.

## Publishing

Releases are git tags. Publishing to a registry is not performed by the repository.

To report a vulnerability, see [SECURITY.md](../SECURITY.md).
