/// @file
/// @brief Biquad filters, a parametric equalizer and a polyphase resampler.
#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

/// @brief The public API of this library.
namespace trysac::dsp_filters {

/// @brief Every error of this library; `code()` is a stable machine-readable identifier.
class FilterError : public std::invalid_argument {
 public:
  /// @brief Creates the error.
  /// @param code Stable identifier such as `invalid_frequency`.
  /// @param message Short human-readable text (never input data).
  FilterError(std::string code, const std::string& message);

  /// @brief The stable machine-readable code.
  /// @return The code.
  [[nodiscard]] const std::string& code() const noexcept;

 private:
  std::string code_;  ///< The stable code.
};

/// @brief Normalized biquad coefficients (a0 is 1): y = b0 x + b1 x1 + b2 x2 - a1 y1 - a2 y2.
struct Coefficients {
  double b0 = 1.0;  ///< Feed-forward coefficient 0.
  double b1 = 0.0;  ///< Feed-forward coefficient 1.
  double b2 = 0.0;  ///< Feed-forward coefficient 2.
  double a1 = 0.0;  ///< Feedback coefficient 1.
  double a2 = 0.0;  ///< Feedback coefficient 2.
};

/// @brief Tells whether both poles are strictly inside the unit circle and every value is finite.
/// @param c The coefficients.
/// @return True when the filter is stable.
[[nodiscard]] bool is_stable(const Coefficients& c) noexcept;

/// @brief Magnitude of the frequency response in decibels.
/// @param c The coefficients.
/// @param frequency Frequency in Hz, from 0 to `sample_rate / 2`.
/// @param sample_rate Sample rate in Hz.
/// @return 20 log10 |H|; negative infinity for an exact zero.
/// @throws FilterError when the rate or the frequency is out of range.
[[nodiscard]] double magnitude_db(const Coefficients& c, double frequency, double sample_rate);

/// @brief A biquad filter in transposed direct form II.
class Biquad {
 public:
  /// @brief Creates a pass-through filter.
  Biquad() = default;

  /// @brief Creates a filter from coefficients.
  /// @param c The coefficients.
  /// @throws FilterError when they are not finite or not stable.
  explicit Biquad(const Coefficients& c);

  /// @brief Low-pass design (Audio EQ Cookbook).
  /// @param sample_rate Sample rate in Hz (positive).
  /// @param frequency Corner frequency in Hz, above 0 and below `sample_rate / 2`.
  /// @param q Quality factor, above 0.
  /// @return Normalized coefficients.
  /// @throws FilterError on invalid parameters.
  [[nodiscard]] static Coefficients lowpass(double sample_rate, double frequency, double q);
  /// @brief High-pass design; parameters and errors as `lowpass`.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Corner frequency in Hz.
  /// @param q Quality factor.
  /// @return Normalized coefficients.
  [[nodiscard]] static Coefficients highpass(double sample_rate, double frequency, double q);
  /// @brief Band-pass design (constant 0 dB peak gain); parameters and errors as `lowpass`.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Centre frequency in Hz.
  /// @param q Quality factor.
  /// @return Normalized coefficients.
  [[nodiscard]] static Coefficients bandpass(double sample_rate, double frequency, double q);
  /// @brief Notch design; parameters and errors as `lowpass`.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Centre frequency in Hz.
  /// @param q Quality factor.
  /// @return Normalized coefficients.
  [[nodiscard]] static Coefficients notch(double sample_rate, double frequency, double q);
  /// @brief All-pass design; parameters and errors as `lowpass`.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Centre frequency in Hz.
  /// @param q Quality factor.
  /// @return Normalized coefficients.
  [[nodiscard]] static Coefficients allpass(double sample_rate, double frequency, double q);
  /// @brief Peaking EQ design; parameters as `lowpass` plus the gain.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Centre frequency in Hz.
  /// @param q Quality factor.
  /// @param gain_db Gain in dB, finite and at most 100 in magnitude.
  /// @return Normalized coefficients.
  /// @throws FilterError on invalid parameters.
  [[nodiscard]] static Coefficients peaking(double sample_rate, double frequency, double q, double gain_db);
  /// @brief Low-shelf design; parameters and errors as `peaking`.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Shelf frequency in Hz.
  /// @param q Quality factor.
  /// @param gain_db Gain in dB.
  /// @return Normalized coefficients.
  [[nodiscard]] static Coefficients low_shelf(double sample_rate, double frequency, double q, double gain_db);
  /// @brief High-shelf design; parameters and errors as `peaking`.
  /// @param sample_rate Sample rate in Hz.
  /// @param frequency Shelf frequency in Hz.
  /// @param q Quality factor.
  /// @param gain_db Gain in dB.
  /// @return Normalized coefficients.
  [[nodiscard]] static Coefficients high_shelf(double sample_rate, double frequency, double q, double gain_db);

  /// @brief Filters a block in place; state carries over between calls.
  /// @param block The samples, replaced by the output.
  void process(std::span<float> block) noexcept;

  /// @brief Filters one sample.
  /// @param x The input sample.
  /// @return The output sample.
  [[nodiscard]] float process_sample(float x) noexcept;

  /// @brief Replaces the coefficients and keeps the state (no validation; use stable ones).
  /// @param c The new coefficients.
  void set_coefficients(const Coefficients& c) noexcept;

  /// @brief The current coefficients.
  /// @return The coefficients.
  [[nodiscard]] const Coefficients& coefficients() const noexcept;

  /// @brief Clears the state.
  void reset() noexcept;

  /// @brief First state variable.
  /// @return The value.
  [[nodiscard]] double z1() const noexcept;

  /// @brief Second state variable.
  /// @return The value.
  [[nodiscard]] double z2() const noexcept;

 private:
  Coefficients coefficients_{};  ///< Current coefficients.
  double z1_ = 0.0;              ///< State 1.
  double z2_ = 0.0;              ///< State 2.
};

/// @brief A series of biquad bands whose coefficients glide to new values without steps.
class Equalizer {
 public:
  /// @brief Creates an equalizer with pass-through bands.
  /// @param max_bands Number of bands, 1 to 64.
  /// @param ramp_samples Samples a change takes; 0 applies it at once.
  /// @throws FilterError when `max_bands` is out of range.
  explicit Equalizer(std::size_t max_bands = 8, std::size_t ramp_samples = 256);

  /// @brief Moves a band to new coefficients over `ramp_samples`.
  /// @param index Band index below `max_bands()`.
  /// @param target Stable target coefficients.
  /// @throws FilterError when the index is out of range or the target is unstable.
  void set_band(std::size_t index, const Coefficients& target);

  /// @brief Filters a block in place through all bands.
  /// @param block The samples.
  void process(std::span<float> block) noexcept;

  /// @brief Number of bands.
  /// @return The count.
  [[nodiscard]] std::size_t max_bands() const noexcept;

  /// @brief Length of a coefficient change in samples.
  /// @return The count.
  [[nodiscard]] std::size_t ramp_samples() const noexcept;

 private:
  /// @brief One band with its ramp state.
  struct Band {
    Biquad filter;              ///< The filter.
    Coefficients current;       ///< Coefficients in use.
    Coefficients target;        ///< Coefficients being approached.
    Coefficients step;          ///< Change per sample.
    std::size_t remaining = 0;  ///< Samples left in the ramp.
  };
  std::vector<Band> bands_;  ///< The bands.
  std::size_t ramp_;         ///< Ramp length.
};

/// @brief Streaming rational resampler (polyphase windowed sinc, Blackman-Harris window).
class Resampler {
 public:
  /// @brief Creates a resampler.
  /// @param in_rate Input rate in Hz.
  /// @param out_rate Output rate in Hz.
  /// @throws FilterError when a rate is zero or the reduced ratio exceeds 4096 in either term.
  Resampler(std::uint32_t in_rate, std::uint32_t out_rate);

  /// @brief Numerator of the reduced ratio in_rate / out_rate.
  /// @return The value (147 for 44100 to 48000).
  [[nodiscard]] std::uint64_t numerator() const noexcept;

  /// @brief Denominator of the reduced ratio in_rate / out_rate.
  /// @return The value (160 for 44100 to 48000).
  [[nodiscard]] std::uint64_t denominator() const noexcept;

  /// @brief Delay of the output in input samples (not compensated: the first outputs are delayed by this much).
  /// @return The latency.
  [[nodiscard]] std::size_t latency() const noexcept;

  /// @brief Number of output samples produced after `input_samples` inputs in total.
  /// @param input_samples Total input samples.
  /// @return The count.
  [[nodiscard]] std::uint64_t output_count(std::uint64_t input_samples) const noexcept;

  /// @brief Resamples a block; state carries over between calls.
  /// @param input Input samples, at most 4194304 per call.
  /// @return The new output samples.
  /// @throws FilterError when the block is too large.
  [[nodiscard]] std::vector<float> process(std::span<const float> input);

  /// @brief Clears the stream state.
  void reset() noexcept;

 private:
  std::uint64_t up_ = 1;       ///< Interpolation factor.
  std::uint64_t down_ = 1;     ///< Decimation factor.
  std::uint64_t half_ = 0;     ///< Half length in input samples.
  std::vector<double> taps_;   ///< Prototype filter.
  std::vector<float> buffer_;  ///< Retained input history.
  std::uint64_t base_ = 0;     ///< Absolute index of buffer_[0].
  std::uint64_t next_ = 0;     ///< Next output index.
};

}  // namespace trysac::dsp_filters
