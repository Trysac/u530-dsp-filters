# Project record

## Objective

Provide Biquad filters, a parametric equalizer and a polyphase resampler for audio, tested against their exact frequency response, so that filter code does not produce clicks, unstable coefficients or a wrong gain unnoticed.

## Scope

- In scope: the public API documented in [README.md](../README.md): `Biquad`, `Coefficients`, `Equalizer`, `Resampler`, `magnitude_db`, `FilterError`.
- Out of scope: reading audio files, plugin formats, FFT and SIMD. Anything that needs dependencies or I/O requires an accepted ADR.

## Timeline

| Date | Event                                                 |
| ---- | ----------------------------------------------------- |
| 2026 | Repository created from the factory utility template. |

## Effort metrics

Measured values only; a value that has not been measured stays "pending measurement".

| Metric                  | Value               |
| ----------------------- | ------------------- |
| Tokens (input / output) | 266412 / 50067      |
| Hours (human)           | pending measurement |
| Cost (USD)              | 0.4344              |
