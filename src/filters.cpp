// NOLINTBEGIN(modernize-use-designated-initializers,readability-math-missing-parentheses,modernize-use-auto,cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,readability-trailing-comma)
#include "trysac/dsp_filters/filters.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <numeric>
#include <utility>

namespace trysac::dsp_filters {

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kStateFloor = 1e-30;
constexpr double kMaxGainDb = 100.0;
constexpr double kAmplitudeDivisor = 40.0;
constexpr double kDecibelScale = 20.0;
constexpr std::size_t kMaxBands = 64;
constexpr std::size_t kMaxBlock = 4194304;
constexpr std::uint64_t kMaxFactor = 4096;
constexpr std::uint64_t kHalfTaps = 32;
constexpr double kPassband = 0.45;
constexpr double kBh0 = 0.35875;
constexpr double kBh1 = 0.48829;
constexpr double kBh2 = 0.14128;
constexpr double kBh3 = 0.01168;

struct Prepared {
  double cos_w0;
  double sin_w0;
  double alpha;
};

Prepared prepare(double sample_rate, double frequency, double q) {
  if (!std::isfinite(sample_rate) || sample_rate <= 0.0) {
    throw FilterError("invalid_sample_rate", "sample rate must be positive and finite");
  }
  if (!(frequency > 0.0) || !(frequency < sample_rate / 2.0)) {
    throw FilterError("invalid_frequency", "frequency must be above 0 and below half the sample rate");
  }
  if (!std::isfinite(q) || q <= 0.0) {
    throw FilterError("invalid_q", "q must be positive and finite");
  }
  const double w0 = 2.0 * kPi * frequency / sample_rate;
  const double s = std::sin(w0);
  return {std::cos(w0), s, s / (2.0 * q)};
}

void check_gain(double gain_db) {
  if (!std::isfinite(gain_db) || std::fabs(gain_db) > kMaxGainDb) {
    throw FilterError("invalid_gain", "gain must be finite and within 100 dB");
  }
}

Coefficients make(double b0, double b1, double b2, double a0, double a1, double a2) {
  return Coefficients{b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0};
}

bool finite(const Coefficients& c) {
  return std::isfinite(c.b0) && std::isfinite(c.b1) && std::isfinite(c.b2) && std::isfinite(c.a1) &&
         std::isfinite(c.a2);
}

}  // namespace

FilterError::FilterError(std::string code, const std::string& message)
    : std::invalid_argument(message), code_(std::move(code)) {}

const std::string& FilterError::code() const noexcept { return code_; }

bool is_stable(const Coefficients& c) noexcept {
  return finite(c) && std::fabs(c.a2) < 1.0 && std::fabs(c.a1) < 1.0 + c.a2;
}

double magnitude_db(const Coefficients& c, double frequency, double sample_rate) {
  if (!std::isfinite(sample_rate) || sample_rate <= 0.0) {
    throw FilterError("invalid_sample_rate", "sample rate must be positive and finite");
  }
  if (!(frequency >= 0.0) || !(frequency <= sample_rate / 2.0)) {
    throw FilterError("invalid_frequency", "frequency must be within 0 and half the sample rate");
  }
  const double w = 2.0 * kPi * frequency / sample_rate;
  const std::complex<double> z1 = std::polar(1.0, -w);
  const std::complex<double> z2 = z1 * z1;
  const std::complex<double> num = c.b0 + c.b1 * z1 + c.b2 * z2;
  const std::complex<double> den = 1.0 + c.a1 * z1 + c.a2 * z2;
  return kDecibelScale * std::log10(std::abs(num) / std::abs(den));
}

Biquad::Biquad(const Coefficients& c) {
  if (!is_stable(c)) {
    throw FilterError("invalid_coefficients", "coefficients must be finite and stable");
  }
  coefficients_ = c;
}

Coefficients Biquad::lowpass(double sample_rate, double frequency, double q) {
  const Prepared p = prepare(sample_rate, frequency, q);
  return make((1.0 - p.cos_w0) / 2.0, 1.0 - p.cos_w0, (1.0 - p.cos_w0) / 2.0, 1.0 + p.alpha, -2.0 * p.cos_w0,
              1.0 - p.alpha);
}

Coefficients Biquad::highpass(double sample_rate, double frequency, double q) {
  const Prepared p = prepare(sample_rate, frequency, q);
  return make((1.0 + p.cos_w0) / 2.0, -(1.0 + p.cos_w0), (1.0 + p.cos_w0) / 2.0, 1.0 + p.alpha, -2.0 * p.cos_w0,
              1.0 - p.alpha);
}

Coefficients Biquad::bandpass(double sample_rate, double frequency, double q) {
  const Prepared p = prepare(sample_rate, frequency, q);
  return make(p.alpha, 0.0, -p.alpha, 1.0 + p.alpha, -2.0 * p.cos_w0, 1.0 - p.alpha);
}

Coefficients Biquad::notch(double sample_rate, double frequency, double q) {
  const Prepared p = prepare(sample_rate, frequency, q);
  return make(1.0, -2.0 * p.cos_w0, 1.0, 1.0 + p.alpha, -2.0 * p.cos_w0, 1.0 - p.alpha);
}

Coefficients Biquad::allpass(double sample_rate, double frequency, double q) {
  const Prepared p = prepare(sample_rate, frequency, q);
  return make(1.0 - p.alpha, -2.0 * p.cos_w0, 1.0 + p.alpha, 1.0 + p.alpha, -2.0 * p.cos_w0, 1.0 - p.alpha);
}

Coefficients Biquad::peaking(double sample_rate, double frequency, double q, double gain_db) {
  const Prepared p = prepare(sample_rate, frequency, q);
  check_gain(gain_db);
  const double a = std::pow(10.0, gain_db / kAmplitudeDivisor);
  return make(1.0 + p.alpha * a, -2.0 * p.cos_w0, 1.0 - p.alpha * a, 1.0 + p.alpha / a, -2.0 * p.cos_w0,
              1.0 - p.alpha / a);
}

Coefficients Biquad::low_shelf(double sample_rate, double frequency, double q, double gain_db) {
  const Prepared p = prepare(sample_rate, frequency, q);
  check_gain(gain_db);
  const double a = std::pow(10.0, gain_db / kAmplitudeDivisor);
  const double t = 2.0 * std::sqrt(a) * p.alpha;
  const double c = p.cos_w0;
  return make(a * ((a + 1.0) - (a - 1.0) * c + t), 2.0 * a * ((a - 1.0) - (a + 1.0) * c),
              a * ((a + 1.0) - (a - 1.0) * c - t), (a + 1.0) + (a - 1.0) * c + t, -2.0 * ((a - 1.0) + (a + 1.0) * c),
              (a + 1.0) + (a - 1.0) * c - t);
}

Coefficients Biquad::high_shelf(double sample_rate, double frequency, double q, double gain_db) {
  const Prepared p = prepare(sample_rate, frequency, q);
  check_gain(gain_db);
  const double a = std::pow(10.0, gain_db / kAmplitudeDivisor);
  const double t = 2.0 * std::sqrt(a) * p.alpha;
  const double c = p.cos_w0;
  return make(a * ((a + 1.0) + (a - 1.0) * c + t), -2.0 * a * ((a - 1.0) + (a + 1.0) * c),
              a * ((a + 1.0) + (a - 1.0) * c - t), (a + 1.0) - (a - 1.0) * c + t, 2.0 * ((a - 1.0) - (a + 1.0) * c),
              (a + 1.0) - (a - 1.0) * c - t);
}

float Biquad::process_sample(float x) noexcept {
  const double in = static_cast<double>(x);
  const double y = coefficients_.b0 * in + z1_;
  z1_ = coefficients_.b1 * in - coefficients_.a1 * y + z2_;
  z2_ = coefficients_.b2 * in - coefficients_.a2 * y;
  if (std::fabs(z1_) < kStateFloor) {
    z1_ = 0.0;
  }
  if (std::fabs(z2_) < kStateFloor) {
    z2_ = 0.0;
  }
  return static_cast<float>(y);
}

void Biquad::process(std::span<float> block) noexcept {
  for (float& s : block) {
    s = process_sample(s);
  }
}

void Biquad::set_coefficients(const Coefficients& c) noexcept { coefficients_ = c; }

const Coefficients& Biquad::coefficients() const noexcept { return coefficients_; }

void Biquad::reset() noexcept {
  z1_ = 0.0;
  z2_ = 0.0;
}

double Biquad::z1() const noexcept { return z1_; }

double Biquad::z2() const noexcept { return z2_; }

Equalizer::Equalizer(std::size_t max_bands, std::size_t ramp_samples) : ramp_(ramp_samples) {
  if (max_bands == 0 || max_bands > kMaxBands) {
    throw FilterError("invalid_band", "band count must be between 1 and 64");
  }
  bands_.resize(max_bands);
}

void Equalizer::set_band(std::size_t index, const Coefficients& target) {
  if (index >= bands_.size()) {
    throw FilterError("invalid_band", "band index out of range");
  }
  if (!is_stable(target)) {
    throw FilterError("invalid_coefficients", "coefficients must be finite and stable");
  }
  Band& band = bands_[index];
  band.target = target;
  if (ramp_ == 0) {
    band.current = target;
    band.remaining = 0;
    band.filter.set_coefficients(target);
    return;
  }
  const double n = static_cast<double>(ramp_);
  band.step = Coefficients{(target.b0 - band.current.b0) / n, (target.b1 - band.current.b1) / n,
                           (target.b2 - band.current.b2) / n, (target.a1 - band.current.a1) / n,
                           (target.a2 - band.current.a2) / n};
  band.remaining = ramp_;
}

void Equalizer::process(std::span<float> block) noexcept {
  for (float& sample : block) {
    float v = sample;
    for (Band& band : bands_) {
      if (band.remaining > 0) {
        --band.remaining;
        if (band.remaining == 0) {
          band.current = band.target;
        } else {
          band.current.b0 += band.step.b0;
          band.current.b1 += band.step.b1;
          band.current.b2 += band.step.b2;
          band.current.a1 += band.step.a1;
          band.current.a2 += band.step.a2;
        }
        if (!is_stable(band.current)) {
          band.current = band.target;
          band.remaining = 0;
        }
        band.filter.set_coefficients(band.current);
      }
      v = band.filter.process_sample(v);
    }
    sample = v;
  }
}

std::size_t Equalizer::max_bands() const noexcept { return bands_.size(); }

std::size_t Equalizer::ramp_samples() const noexcept { return ramp_; }

Resampler::Resampler(std::uint32_t in_rate, std::uint32_t out_rate) {
  if (in_rate == 0 || out_rate == 0) {
    throw FilterError("invalid_ratio", "rates must be positive");
  }
  const std::uint64_t g = std::gcd(static_cast<std::uint64_t>(in_rate), static_cast<std::uint64_t>(out_rate));
  down_ = in_rate / g;
  up_ = out_rate / g;
  if (up_ > kMaxFactor || down_ > kMaxFactor) {
    throw FilterError("invalid_ratio", "reduced ratio is too large");
  }
  const std::uint64_t ratio = std::max<std::uint64_t>(1, (down_ + up_ - 1) / up_);
  half_ = kHalfTaps * ratio;
  const std::uint64_t centre = half_ * up_;
  const std::uint64_t length = 2 * centre + 1;
  const double cutoff =
      kPassband * std::min(1.0, static_cast<double>(up_) / static_cast<double>(down_)) / static_cast<double>(up_);
  taps_.resize(length);
  double sum = 0.0;
  for (std::uint64_t k = 0; k < length; ++k) {
    const double t = static_cast<double>(k) - static_cast<double>(centre);
    const double ideal = (k == centre) ? 2.0 * cutoff : std::sin(2.0 * kPi * cutoff * t) / (kPi * t);
    const double phase = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(length - 1);
    const double window = kBh0 - kBh1 * std::cos(phase) + kBh2 * std::cos(2.0 * phase) - kBh3 * std::cos(3.0 * phase);
    taps_[k] = ideal * window;
    sum += taps_[k];
  }
  const double scale = static_cast<double>(up_) / sum;
  for (double& tap : taps_) {
    tap *= scale;
  }
}

std::uint64_t Resampler::numerator() const noexcept { return down_; }

std::uint64_t Resampler::denominator() const noexcept { return up_; }

std::size_t Resampler::latency() const noexcept { return static_cast<std::size_t>(half_); }

std::uint64_t Resampler::output_count(std::uint64_t input_samples) const noexcept {
  return (input_samples * up_ + down_ - 1) / down_;
}

std::vector<float> Resampler::process(std::span<const float> input) {
  if (input.size() > kMaxBlock) {
    throw FilterError("input_too_large", "input block exceeds 4194304 samples");
  }
  buffer_.insert(buffer_.end(), input.begin(), input.end());
  const std::uint64_t total = base_ + buffer_.size();
  const std::uint64_t length = taps_.size();
  const auto first_input = [&](std::uint64_t u) -> std::uint64_t {
    return (u + 1 <= length) ? 0 : (u - length + up_) / up_;
  };
  std::vector<float> out;
  out.reserve(input.size() * up_ / down_ + 2);
  for (;;) {
    const std::uint64_t u = next_ * down_;
    const std::uint64_t last = u / up_;
    if (last >= total) {
      break;
    }
    double acc = 0.0;
    for (std::uint64_t i = first_input(u); i <= last; ++i) {
      acc += taps_[u - i * up_] * static_cast<double>(buffer_[i - base_]);
    }
    out.push_back(static_cast<float>(acc));
    ++next_;
  }
  const std::uint64_t keep_from = first_input(next_ * down_);
  if (keep_from > base_) {
    const std::uint64_t drop = std::min<std::uint64_t>(keep_from - base_, buffer_.size());
    buffer_.erase(buffer_.begin(), buffer_.begin() + static_cast<std::ptrdiff_t>(drop));
    base_ += drop;
  }
  return out;
}

void Resampler::reset() noexcept {
  buffer_.clear();
  base_ = 0;
  next_ = 0;
}

}  // namespace trysac::dsp_filters
// NOLINTEND(modernize-use-designated-initializers,readability-math-missing-parentheses,modernize-use-auto,cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,readability-trailing-comma)
