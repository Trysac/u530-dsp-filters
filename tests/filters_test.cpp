#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <vector>

#include "trysac/dsp_filters/filters.hpp"

namespace df = trysac::dsp_filters;

namespace {

constexpr double kPi = std::numbers::pi;

// Deterministic SplitMix64: reproducible random parameters without a std engine seed.
class SplitMix64 {
 public:
  explicit SplitMix64(std::uint64_t seed) : state_(seed) {}

  std::uint64_t next() {
    state_ += 0x9E3779B97F4A7C15ULL;
    std::uint64_t z = state_;
    z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31U);
  }

  double unit() { return static_cast<double>(next() >> 11U) / 9007199254740992.0; }

 private:
  std::uint64_t state_;
};

std::vector<float> sine(std::size_t n, double freq, double rate, double amp) {
  std::vector<float> v(n);
  for (std::size_t i = 0; i < n; ++i) {
    v.at(i) = static_cast<float>(amp * std::sin(2.0 * kPi * freq * static_cast<double>(i) / rate));
  }
  return v;
}

double rms(const std::vector<float>& v, std::size_t from, std::size_t count) {
  double s = 0.0;
  for (std::size_t i = from; i < from + count; ++i) {
    s += static_cast<double>(v.at(i)) * static_cast<double>(v.at(i));
  }
  return std::sqrt(s / static_cast<double>(count));
}

bool near(double a, double b) { return std::fabs(a - b) < 1e-12; }

// Prints how long the biquad takes against a plain direct form I loop. Asserts nothing.
void print_timing() {
  std::vector<float> a = sine(std::size_t{1} << 20U, 1000.0, 48000.0, 0.5);
  std::vector<float> b = a;
  const df::Coefficients c = df::Biquad::lowpass(48000, 1000, 0.7071);
  df::Biquad f(c);
  const auto t0 = std::chrono::steady_clock::now();
  f.process(a);
  const auto t1 = std::chrono::steady_clock::now();
  double x1 = 0.0;
  double x2 = 0.0;
  double y1 = 0.0;
  double y2 = 0.0;
  for (float& s : b) {
    const double x = s;
    const double y = (c.b0 * x) + (c.b1 * x1) + (c.b2 * x2) - (c.a1 * y1) - (c.a2 * y2);
    x2 = x1;
    x1 = x;
    y2 = y1;
    y1 = y;
    s = static_cast<float>(y);
  }
  const auto t2 = std::chrono::steady_clock::now();
  std::cout << "tdf2 ns: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()
            << " df1 ns: " << std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count() << "\n";
}

using Design3 = std::function<df::Coefficients(double, double, double)>;

std::vector<Design3> designs() {
  return {
      df::Biquad::lowpass,
      df::Biquad::highpass,
      df::Biquad::bandpass,
      df::Biquad::notch,
      df::Biquad::allpass,
      [](double s, double f, double q) { return df::Biquad::peaking(s, f, q, 6.0); },
      [](double s, double f, double q) { return df::Biquad::low_shelf(s, f, q, 6.0); },
      [](double s, double f, double q) { return df::Biquad::high_shelf(s, f, q, 6.0); },
  };
}

}  // namespace

TEST_CASE("lowpass equals the Audio EQ Cookbook", "[biquad]") {
  const df::Coefficients c = df::Biquad::lowpass(48000, 1000, 0.7071);
  const double w0 = 2.0 * kPi * 1000.0 / 48000.0;
  const double cs = std::cos(w0);
  const double alpha = std::sin(w0) / (2.0 * 0.7071);
  const double a0 = 1.0 + alpha;
  CHECK(near(c.b0, (1.0 - cs) / 2.0 / a0));
  CHECK(near(c.b1, (1.0 - cs) / a0));
  CHECK(near(c.b2, (1.0 - cs) / 2.0 / a0));
  CHECK(near(c.a1, -2.0 * cs / a0));
  CHECK(near(c.a2, (1.0 - alpha) / a0));
}

TEST_CASE("other designs equal the cookbook", "[biquad]") {
  const double w0 = 2.0 * kPi * 2000.0 / 44100.0;
  const double cs = std::cos(w0);
  const double alpha = std::sin(w0) / (2.0 * 1.5);
  const double a0 = 1.0 + alpha;
  const df::Coefficients hp = df::Biquad::highpass(44100, 2000, 1.5);
  CHECK(near(hp.b0, (1.0 + cs) / 2.0 / a0));
  CHECK(near(hp.b1, -(1.0 + cs) / a0));
  const df::Coefficients bp = df::Biquad::bandpass(44100, 2000, 1.5);
  CHECK(near(bp.b0, alpha / a0));
  CHECK(near(bp.b1, 0.0));
  CHECK(near(bp.b2, -alpha / a0));
  const df::Coefficients nt = df::Biquad::notch(44100, 2000, 1.5);
  CHECK(near(nt.b0, 1.0 / a0));
  CHECK(near(nt.b1, -2.0 * cs / a0));
  const df::Coefficients ap = df::Biquad::allpass(44100, 2000, 1.5);
  CHECK(near(ap.b0, (1.0 - alpha) / a0));
  CHECK(near(ap.b2, (1.0 + alpha) / a0));
  const double a = std::pow(10.0, 3.0 / 40.0);
  const df::Coefficients pk = df::Biquad::peaking(44100, 2000, 1.5, 3.0);
  const double pa0 = 1.0 + (alpha / a);
  CHECK(near(pk.b0, (1.0 + (alpha * a)) / pa0));
  CHECK(near(pk.a2, (1.0 - (alpha / a)) / pa0));
  const double t = 2.0 * std::sqrt(a) * alpha;
  const df::Coefficients ls = df::Biquad::low_shelf(44100, 2000, 1.5, 3.0);
  const double la0 = (a + 1.0) + ((a - 1.0) * cs) + t;
  CHECK(near(ls.b0, a * (((a + 1.0) - ((a - 1.0) * cs)) + t) / la0));
  CHECK(near(ls.a1, -2.0 * (((a - 1.0) + ((a + 1.0) * cs))) / la0));
  const df::Coefficients hs = df::Biquad::high_shelf(44100, 2000, 1.5, 3.0);
  const double ha0 = ((a + 1.0) - ((a - 1.0) * cs)) + t;
  CHECK(near(hs.b0, a * (((a + 1.0) + ((a - 1.0) * cs)) + t) / ha0));
  CHECK(near(hs.a2, (((a + 1.0) - ((a - 1.0) * cs)) - t) / ha0));
}

TEST_CASE("invalid parameters throw FilterError", "[biquad]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (const Design3& d : designs()) {
    CHECK_THROWS_AS(static_cast<void>(d(48000, 24000, 1.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(48000, 30000, 1.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(48000, 1000, 0.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(48000, 1000, -1.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(48000, 0, 1.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(48000, nan, 1.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(0, 1000, 1.0)), df::FilterError);
    CHECK_THROWS_AS(static_cast<void>(d(48000, 1000, nan)), df::FilterError);
  }
  CHECK_THROWS_AS(static_cast<void>(df::Biquad::peaking(48000, 1000, 1.0, nan)), df::FilterError);
  CHECK_THROWS_AS(static_cast<void>(df::Biquad::low_shelf(48000, 1000, 1.0, 500.0)), df::FilterError);
  try {
    static_cast<void>(df::Biquad::lowpass(48000, 24000, 1.0));
    FAIL("expected an error");
  } catch (const df::FilterError& e) {
    CHECK(e.code() == "invalid_frequency");
  }
}

TEST_CASE("magnitude_db of the low-pass is -3.01", "[response]") {
  const df::Coefficients c = df::Biquad::lowpass(48000, 1000, 0.7071);
  CHECK(std::fabs(df::magnitude_db(c, 1000, 48000) - (-3.01)) < 0.01);
  CHECK(std::fabs(df::magnitude_db(c, 0, 48000)) < 1e-9);
  CHECK_THROWS_AS(static_cast<void>(df::magnitude_db(c, 30000, 48000)), df::FilterError);
  CHECK_THROWS_AS(static_cast<void>(df::magnitude_db(c, -1, 48000)), df::FilterError);
  CHECK_THROWS_AS(static_cast<void>(df::magnitude_db(c, 100, 0)), df::FilterError);
}

TEST_CASE("one block equals ten smaller blocks", "[biquad]") {
  std::vector<float> a = sine(1000, 440.0, 48000.0, 0.7);
  std::vector<float> b = a;
  const df::Coefficients c = df::Biquad::bandpass(48000, 500, 2.0);
  df::Biquad one(c);
  df::Biquad ten(c);
  one.process(a);
  for (std::size_t i = 0; i < 10; ++i) {
    ten.process(std::span<float>(b).subspan(i * 100, 100));
  }
  CHECK(a == b);
}

TEST_CASE("peaking +6 dB at 1000 Hz is 6 dB louder", "[biquad]") {
  const std::vector<float> in = sine(9600, 1000.0, 48000.0, 0.5);
  std::vector<float> out = in;
  df::Biquad f(df::Biquad::peaking(48000, 1000, 1.0, 6.0));
  f.process(out);
  const double gain = 20.0 * std::log10(rms(out, 4800, 4800) / rms(in, 4800, 4800));
  CHECK(std::fabs(gain - 6.0) < 0.05);
}

TEST_CASE("tiny values become zero in the state", "[biquad]") {
  df::Biquad f(df::Biquad::lowpass(48000, 1000, 0.7071));
  std::vector<float> block(48000, 0.0F);
  block.at(0) = 1.0F;
  for (int i = 0; i < 10; ++i) {
    f.process(block);
    block.assign(48000, 0.0F);
  }
  CHECK(std::fpclassify(f.z1()) == FP_ZERO);
  CHECK(std::fpclassify(f.z2()) == FP_ZERO);
}

TEST_CASE("biquad accessors and validation", "[biquad]") {
  df::Biquad f;
  CHECK(f.process_sample(0.25F) == 0.25F);
  f.set_coefficients(df::Biquad::lowpass(48000, 1000, 1.0));
  static_cast<void>(f.process_sample(1.0F));
  CHECK(f.z1() != 0.0);
  f.reset();
  CHECK(f.z1() == 0.0);
  CHECK(f.z2() == 0.0);
  CHECK(f.coefficients().b0 > 0.0);
  df::Coefficients bad;
  bad.a2 = 1.5;
  CHECK_FALSE(df::is_stable(bad));
  CHECK_THROWS_AS(df::Biquad(bad), df::FilterError);
  bad.a2 = std::numeric_limits<double>::infinity();
  CHECK_FALSE(df::is_stable(bad));
}

TEST_CASE("stable_for_random_parameters", "[biquad]") {
  constexpr std::uint64_t kSeed = 12345U;
  SplitMix64 rng(kSeed);
  for (int i = 0; i < 1000; ++i) {
    const double rate = 8000.0 + (rng.unit() * 184000.0);
    const double freq = 10.0 + (rng.unit() * ((0.499 * rate) - 10.0));
    const double q = 0.1 + (rng.unit() * 9.9);
    const double gain = -24.0 + (rng.unit() * 48.0);
    df::Coefficients c;
    switch (rng.next() % 8U) {
      case 0:
        c = df::Biquad::lowpass(rate, freq, q);
        break;
      case 1:
        c = df::Biquad::highpass(rate, freq, q);
        break;
      case 2:
        c = df::Biquad::bandpass(rate, freq, q);
        break;
      case 3:
        c = df::Biquad::notch(rate, freq, q);
        break;
      case 4:
        c = df::Biquad::allpass(rate, freq, q);
        break;
      case 5:
        c = df::Biquad::peaking(rate, freq, q, gain);
        break;
      case 6:
        c = df::Biquad::low_shelf(rate, freq, q, gain);
        break;
      default:
        c = df::Biquad::high_shelf(rate, freq, q, gain);
        break;
    }
    const std::complex<double> disc = std::sqrt(std::complex<double>((c.a1 * c.a1) - (4.0 * c.a2), 0.0));
    const std::complex<double> p1 = (-c.a1 + disc) / 2.0;
    const std::complex<double> p2 = (-c.a1 - disc) / 2.0;
    CHECK(std::abs(p1) < 1.0);
    CHECK(std::abs(p2) < 1.0);
    CHECK(df::is_stable(c));
  }
}

TEST_CASE("equalizer ramps without large steps", "[equalizer]") {
  df::Equalizer eq(4, 480);
  CHECK(eq.max_bands() == 4);
  CHECK(eq.ramp_samples() == 480);
  std::vector<float> x = sine(4800, 1000.0, 48000.0, 0.5);
  const std::vector<float> original = x;
  eq.set_band(0, df::Biquad::peaking(48000, 1000, 1.0, 6.0));
  eq.process(x);
  float largest = 0.0F;
  for (std::size_t i = 1; i < x.size(); ++i) {
    largest = std::max(largest, std::fabs(x.at(i) - x.at(i - 1)));
  }
  CHECK(largest < 0.2F);
  CHECK(rms(x, 3600, 1200) > 1.5 * rms(original, 3600, 1200));
}

TEST_CASE("equalizer pass-through, immediate mode and errors", "[equalizer]") {
  df::Equalizer pass(2, 16);
  std::vector<float> a = sine(100, 300.0, 48000.0, 0.5);
  std::vector<float> b = a;
  pass.process(b);
  CHECK(a == b);
  df::Equalizer now(1, 0);
  const df::Coefficients c = df::Biquad::lowpass(48000, 2000, 0.7);
  now.set_band(0, c);
  df::Biquad direct(c);
  now.process(a);
  direct.process(b);
  CHECK(a == b);
  CHECK_THROWS_AS(now.set_band(1, c), df::FilterError);
  df::Coefficients bad;
  bad.a2 = 2.0;
  CHECK_THROWS_AS(now.set_band(0, bad), df::FilterError);
  CHECK_THROWS_AS(df::Equalizer(0, 1), df::FilterError);
  CHECK_THROWS_AS(df::Equalizer(65, 1), df::FilterError);
}

TEST_CASE("equalizer reaches the target after the ramp", "[equalizer]") {
  df::Equalizer eq(1, 10);
  const df::Coefficients c = df::Biquad::peaking(48000, 1000, 1.0, 6.0);
  eq.set_band(0, c);
  std::vector<float> warm(10, 0.0F);
  eq.process(warm);
  std::vector<float> in = sine(9600, 1000.0, 48000.0, 0.5);
  const std::vector<float> ref = in;
  eq.process(in);
  CHECK(std::fabs((20.0 * std::log10(rms(in, 4800, 4800) / rms(ref, 4800, 4800))) - 6.0) < 0.05);
}

TEST_CASE("Resampler(44100, 48000) reduces the ratio", "[resampler]") {
  df::Resampler r(44100, 48000);
  CHECK(r.numerator() == 147);
  CHECK(r.denominator() == 160);
  CHECK(r.latency() == 32);
  const std::vector<float> in = sine(44100, 1000.0, 44100.0, 0.5);
  const std::vector<float> out = r.process(in);
  const std::int64_t expected = 48000;
  CHECK(std::llabs(static_cast<std::int64_t>(out.size()) - expected) <= 1);
  CHECK(r.output_count(44100) == out.size());
}

TEST_CASE("resampled sine keeps its frequency with SNR over 80 dB", "[resampler]") {
  df::Resampler r(44100, 48000);
  const std::vector<float> out = r.process(sine(20000, 1000.0, 44100.0, 0.5));
  const std::size_t skip = 480;
  const std::size_t n = 4800;
  REQUIRE(out.size() >= skip + n);
  double sc = 0.0;
  double ss = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double ph = 2.0 * kPi * 1000.0 * static_cast<double>(skip + i) / 48000.0;
    sc += static_cast<double>(out.at(skip + i)) * std::cos(ph);
    ss += static_cast<double>(out.at(skip + i)) * std::sin(ph);
  }
  const double a = 2.0 * sc / static_cast<double>(n);
  const double b = 2.0 * ss / static_cast<double>(n);
  double signal = 0.0;
  double noise = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double ph = 2.0 * kPi * 1000.0 * static_cast<double>(skip + i) / 48000.0;
    const double fit = (a * std::cos(ph)) + (b * std::sin(ph));
    const double err = static_cast<double>(out.at(skip + i)) - fit;
    signal += fit * fit;
    noise += err * err;
  }
  CHECK(10.0 * std::log10(signal / noise) > 80.0);
  CHECK(std::fabs(std::hypot(a, b) - 0.5) < 0.01);
}

TEST_CASE("resampler streaming, other ratios, reset and errors", "[resampler]") {
  const std::vector<float> in = sine(3000, 700.0, 48000.0, 0.5);
  df::Resampler whole(48000, 44100);
  df::Resampler parts(48000, 44100);
  const std::vector<float> expected = whole.process(in);
  std::vector<float> got;
  for (std::size_t i = 0; i < in.size(); i += 7) {
    const std::vector<float> piece =
        parts.process(std::span<const float>(in).subspan(i, std::min<std::size_t>(7, in.size() - i)));
    got.insert(got.end(), piece.begin(), piece.end());
  }
  CHECK(got == expected);
  parts.reset();
  CHECK(parts.process(in) == expected);
  df::Resampler same(8000, 8000);
  CHECK(same.numerator() == 1);
  CHECK(same.process(in).size() == in.size());
  df::Resampler down(48000, 8000);
  CHECK(down.numerator() == 6);
  CHECK(down.denominator() == 1);
  CHECK(down.process(in).size() == 500);
  CHECK_THROWS_AS(df::Resampler(0, 48000), df::FilterError);
  CHECK_THROWS_AS(df::Resampler(44100, 0), df::FilterError);
  CHECK_THROWS_AS(df::Resampler(1, 100000), df::FilterError);
  df::Resampler r(1, 2);
  const std::vector<float> huge(4194305, 0.0F);
  CHECK_THROWS_AS(static_cast<void>(r.process(huge)), df::FilterError);
}

TEST_CASE("output_count matches the actual output size", "[resampler]") {
  const std::vector<std::array<std::uint32_t, 2>> rates = {
      {44100, 48000}, {48000, 44100}, {8000, 48000}, {48000, 8000}, {22050, 44100},
  };
  for (const auto& rr : rates) {
    for (const std::size_t block : {std::size_t{1}, std::size_t{97}, std::size_t{5000}}) {
      df::Resampler r(rr.at(0), rr.at(1));
      const std::vector<float> in = sine(5000, 300.0, rr.at(0), 0.5);
      std::uint64_t total = 0;
      for (std::size_t i = 0; i < in.size(); i += block) {
        total += r.process(std::span<const float>(in).subspan(i, std::min(block, in.size() - i))).size();
      }
      CHECK(total == r.output_count(in.size()));
    }
  }
}

TEST_CASE("equalizer ramp between extreme designs stays bounded", "[equalizer]") {
  df::Equalizer eq(1, 256);
  eq.set_band(0, df::Biquad::lowpass(48000, 20, 10.0));
  std::vector<float> x = sine(2000, 1000.0, 48000.0, 0.5);
  eq.process(x);
  eq.set_band(0, df::Biquad::highpass(48000, 20000, 10.0));
  x = sine(2000, 1000.0, 48000.0, 0.5);
  eq.process(x);
  for (const float v : x) {
    CHECK(std::isfinite(v));
    CHECK(std::fabs(v) < 100.0F);
  }
}

TEST_CASE("timing comparison prints numbers", "[.benchmark]") { print_timing(); }

TEST_CASE("a frequency of sample_rate / 2 or more throws", "[biquad]") {
  CHECK_THROWS_AS(static_cast<void>(df::Biquad::lowpass(48000, 24000, 1.0)), df::FilterError);
  CHECK_THROWS_AS(static_cast<void>(df::Biquad::lowpass(48000, 24001, 1.0)), df::FilterError);
}

TEST_CASE("q <= 0 throws", "[biquad]") {
  CHECK_THROWS_AS(static_cast<void>(df::Biquad::lowpass(48000, 1000, 0.0)), df::FilterError);
  CHECK_THROWS_AS(static_cast<void>(df::Biquad::lowpass(48000, 1000, -0.5)), df::FilterError);
}

TEST_CASE("ratio 147/160", "[resampler]") {
  const df::Resampler r(44100, 48000);
  CHECK(r.numerator() == 147);
  CHECK(r.denominator() == 160);
}
