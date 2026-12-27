# Ramp equalizer coefficients linearly and use a windowed-sinc polyphase resampler

Status: accepted (generated, pending human review)

## Context

Changing biquad coefficients abruptly makes clicks, and resampling needs a controlled filter with a known delay without external libraries.

## Decision

The equalizer interpolates the five normalized coefficients linearly over a configurable number of samples; targets must be stable, and the mix of two stable sets is stable since the (a1, a2) stability region is convex. The resampler reduces the rate ratio and evaluates a Blackman-Harris windowed-sinc prototype in polyphase form, with a causal delay reported by latency().

## Consequences

No clicks and no dependencies, and the response is checkable. Costs: about 2*32*max(1,M/L) taps per output, a 4096 limit on the reduced ratio terms, and a Blackman-Harris design with a fixed 0.45 passband instead of tunable quality.
