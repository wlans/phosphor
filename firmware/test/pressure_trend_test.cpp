// Host test for the pressure tendency (PressureTrend.h, the same file the device runs):
//   g++ -std=c++11 -O2 -Wall -o /tmp/pressure_trend_test firmware/test/pressure_trend_test.cpp && /tmp/pressure_trend_test
// Realistic hourly sea-level pressure histories (hPa, to 0.1 like Open-Meteo): steady, noisy, rising and falling at a
// steady, growing or easing rate, reversals, and the data problems the fetch can meet: gaps, duplicates, stale data,
// forecast hours, irregular times, bad values, unsorted input.
#include <cmath>
#include <cstdio>
#include <vector>
#include "../src/boards/touch349/gadget/PressureTrend.h"

using namespace ptrend;

static int failures = 0, checks = 0;

#define CHECK(cond, ...)                                    \
  do {                                                      \
    checks++;                                               \
    if (!(cond)) {                                          \
      failures++;                                           \
      std::printf("FAIL %s:%d: %s: ", __FILE__, __LINE__, #cond); \
      std::printf(__VA_ARGS__);                             \
      std::printf("\n");                                    \
    }                                                       \
  } while (0)

static const int64_t H = 1765065600;  // a whole hour (unix seconds): "this hour"
static const int64_t NOW = H + 45 * 60;  // the current reading, 45 minutes into it

// Four hourly values at H-3, H-2, H-1, H.
static std::vector<Sample> hourly(float a, float b, float c, float d)
{
  return { { H - 3 * 3600, a }, { H - 2 * 3600, b }, { H - 3600, c }, { H, d } };
}

// Thirteen quarter-hour values back from NOW (NOW - 3 h ... NOW, as Open-Meteo's minutely_15), p(x) with x in hours
// from NOW, rounded to 0.1 hPa, plus an optional jitter in tenths per value.
static std::vector<Sample> quarter(double (*p)(double), const int *jitter = nullptr)
{
  std::vector<Sample> s;
  for (int i = 0; i <= 12; i++) {
    double x = (i - 12) * 0.25;
    double v = p(x) + (jitter ? jitter[i] * 0.1 : 0);
    s.push_back({ NOW + (int64_t)(x * 3600), (float)(std::round(v * 10) / 10) });
  }
  return s;
}

static Result run(const std::vector<Sample> &s, int64_t now = NOW, const Config &cfg = Config())
{
  return analyze(s.data(), (int)s.size(), now, cfg);
}

static bool near(float a, float b, float eps = 0.01f) { return std::fabs(a - b) <= eps; }

static void expectShape(const char *name, const std::vector<Sample> &s, Pattern want, int arrow)
{
  Result r = run(s);
  CHECK(r.valid, "%s: not valid", name);
  CHECK(r.pattern == want, "%s: got \"%s\", want \"%s\" (change %+.2f, rates %.2f %.2f %.2f, fit %.2f, accel %.2f)", name,
        patternName(r.pattern), patternName(want), r.change, r.rates[0], r.rates[1], r.rates[2], r.rate_fit, r.accel);
  CHECK(r.arrow == arrow, "%s: arrow %d, want %d (change %+.2f)", name, r.arrow, arrow, r.change);
}

int main()
{
  // ---- The nine shapes ----
  expectShape("flat", hourly(1013.0f, 1013.1f, 1013.0f, 1013.1f), Pattern::Steady, 0);
  expectShape("noisy flat", hourly(1015.2f, 1015.0f, 1015.2f, 1015.1f), Pattern::Steady, 0);
  expectShape("tiny wiggle is no reversal", hourly(1012.0f, 1012.2f, 1012.0f, 1012.2f), Pattern::Steady, 0);

  expectShape("rising steadily", hourly(1008.0f, 1009.0f, 1010.0f, 1011.0f), Pattern::RiseSteadily, 2);
  expectShape("rising steadily, noisy steps", hourly(1008.0f, 1009.1f, 1009.9f, 1011.0f), Pattern::RiseSteadily, 2);
  expectShape("rising unsteadily (one jump)", hourly(1008.0f, 1008.5f, 1010.0f, 1010.6f), Pattern::RiseSteadily, 2);
  expectShape("rising faster", hourly(1008.0f, 1008.3f, 1009.0f, 1010.2f), Pattern::RiseFaster, 2);
  expectShape("steady, then rising (WMO 3)", hourly(1010.0f, 1010.0f, 1010.1f, 1011.4f), Pattern::RiseFaster, 1);
  expectShape("rising slower", hourly(1008.0f, 1009.2f, 1009.9f, 1010.2f), Pattern::RiseSlowing, 2);
  expectShape("rising, then steady (WMO 1)", hourly(1010.0f, 1011.0f, 1011.9f, 1011.9f), Pattern::RiseSlowing, 1);

  expectShape("falling steadily", hourly(1020.0f, 1019.0f, 1018.0f, 1017.0f), Pattern::FallSteadily, -2);
  expectShape("falling faster (a deepening low)", hourly(1005.0f, 1004.4f, 1003.2f, 1001.0f), Pattern::FallFaster, -2);
  expectShape("falling slower", hourly(1005.0f, 1003.5f, 1002.6f, 1002.3f), Pattern::FallSlowing, -2);
  expectShape("falling, then steady (WMO 6)", hourly(1012.0f, 1011.0f, 1010.1f, 1010.1f), Pattern::FallSlowing, -1);

  expectShape("rising, then falling", hourly(1010.0f, 1011.0f, 1011.2f, 1010.4f), Pattern::RiseThenFall, 0);
  expectShape("rising, then falling below the start", hourly(1010.0f, 1010.5f, 1009.5f, 1008.5f), Pattern::RiseThenFall, -1);
  expectShape("falling, then rising", hourly(1012.0f, 1011.0f, 1010.8f, 1011.6f), Pattern::FallThenRise, 0);
  expectShape("falling, then rising above the start", hourly(1012.0f, 1011.2f, 1012.4f, 1013.6f), Pattern::FallThenRise, 1);

  // ---- 15-minute series (what the device fetches) ----
  static const int JIT[13] = { 0, 1, -1, 0, 1, 0, -1, 1, 0, -1, 0, 1, 0 };
  auto q = [](const char *name, std::vector<Sample> s, Pattern want, int arrow) {
    Result r = run(s);
    CHECK(r.valid && r.samples == 13 && r.n_hourly == 3, "%s: valid %d, %d samples, %d hourly rates", name, r.valid,
          r.samples, r.n_hourly);
    CHECK(r.pattern == want, "%s: got \"%s\", want \"%s\" (change %+.2f, hourly %.2f %.2f %.2f, accel %.2f)", name,
          patternName(r.pattern), patternName(want), r.change, r.hourly[0], r.hourly[1], r.hourly[2], r.accel);
    CHECK(r.arrow == arrow, "%s: arrow %d, want %d (change %+.2f)", name, r.arrow, arrow, r.change);
  };
  q("15 min: rising steadily", quarter([](double x) { return 1012 + 0.5 * x; }), Pattern::RiseSteadily, 1);
  q("15 min: rising steadily, jitter", quarter([](double x) { return 1012 + 0.5 * x; }, JIT), Pattern::RiseSteadily, 1);
  q("15 min: steady, jitter", quarter([](double) { return 1018.0; }, JIT), Pattern::Steady, 0);
  q("15 min: falling faster", quarter([](double x) { return 1000 - 1.2 * x - 0.15 * x * x; }), Pattern::FallFaster, -2);
  q("15 min: falling faster, jitter", quarter([](double x) { return 1000 - 1.2 * x - 0.15 * x * x; }, JIT),
    Pattern::FallFaster, -2);
  q("15 min: rising slower", quarter([](double x) { return 1015 + 0.3 * x - 0.15 * x * x; }), Pattern::RiseSlowing, 2);
  q("15 min: rising, then falling", quarter([](double x) { return 1012 - 0.3 * (x + 1.2) * (x + 1.2); }),
    Pattern::RiseThenFall, 0);
  q("15 min: falling, then rising", quarter([](double x) { return 1009 + 0.4 * (x + 1.5) * (x + 1.5); }),
    Pattern::FallThenRise, 0);
  {  // one quarter-hour missing: nothing changes
    auto s = quarter([](double x) { return 1012 + 0.5 * x; });
    s.erase(s.begin() + 5);
    Result r = run(s);
    CHECK(r.valid && r.samples == 12 && r.n_hourly == 3 && r.pattern == Pattern::RiseSteadily, "15 min, gap: %s",
          patternName(r.pattern));
  }
  {  // values interpolated from hourly ones (Open-Meteo outside North America and Central Europe): same as hourly
    auto h = hourly(1008.0f, 1008.3f, 1009.0f, 1010.2f);
    std::vector<Sample> s;
    for (int i = 0; i <= 12; i++) {
      int k = i / 4, f = i % 4;
      float v = f ? h[k].hpa + (h[k + 1].hpa - h[k].hpa) * f / 4.0f : h[k].hpa;
      s.push_back({ H - 3 * 3600 + i * 900, v });
    }
    Result a = run(h), b = run(s);
    CHECK(a.pattern == b.pattern && near(a.change, b.change) && b.n_hourly == 3 && near(a.hourly[2], b.hourly[2]),
          "interpolated: %s vs %s", patternName(a.pattern), patternName(b.pattern));
  }
  {  // a 15-minute step is not a rate: a single 0.1 hPa tick reads as 0.4 hPa/h, the hourly rates do not
    Result r = run(quarter([](double x) { return 1012 + 0.5 * x; }, JIT));
    CHECK(std::fabs(r.hourly[2] - r.hourly[0]) < 0.3f, "hourly rates steady under jitter: %.2f %.2f", r.hourly[0],
          r.hourly[2]);
  }

  // ---- WMO code figures, which for a reversal depend on where it ended ----
  CHECK(wmoCode(run(hourly(1010.0f, 1011.0f, 1011.2f, 1010.4f))) == 0, "rise-fall, higher: code 0");
  CHECK(wmoCode(run(hourly(1010.0f, 1010.5f, 1009.5f, 1008.5f))) == 8, "rise-fall, lower: code 8");
  CHECK(wmoCode(run(hourly(1012.0f, 1011.0f, 1010.8f, 1011.6f))) == 5, "fall-rise, lower: code 5");
  CHECK(wmoCode(run(hourly(1012.0f, 1011.2f, 1012.4f, 1013.6f))) == 3, "fall-rise, higher: code 3");
  CHECK(wmoCode(run(hourly(1013.0f, 1013.1f, 1013.0f, 1013.1f))) == 4, "steady: code 4");
  CHECK(wmoCode(run(hourly(1020.0f, 1019.0f, 1018.0f, 1017.0f))) == 7, "falling: code 7");

  // ---- Numbers ----
  {
    Result r = run(hourly(1008.0f, 1009.0f, 1010.0f, 1011.0f));
    CHECK(near(r.change, 3.0f), "change %.3f", r.change);
    CHECK(r.n_rates == 3 && near(r.rates[0], 1) && near(r.rates[1], 1) && near(r.rates[2], 1), "rates");
    CHECK(near(r.rate_recent, 1.0f), "recent rate %.3f", r.rate_recent);
    CHECK(near(r.rate_fit, 1.0f), "fit rate %.3f", r.rate_fit);
    CHECK(near(r.accel, 0.0f), "accel %.3f", r.accel);
    CHECK(r.reversals == 0, "reversals %d", r.reversals);
  }
  {  // an exact parabola p = 1010 + 0.5 x + 0.2 x^2 (x hours from the newest value): rate 0.5, acceleration 0.4
    std::vector<Sample> s;
    for (int i = -3; i <= 0; i++) s.push_back({ H + i * 3600, (float)(1010 + 0.5 * i + 0.2 * i * i) });
    Result r = run(s);
    CHECK(near(r.rate_fit, 0.5f, 0.005f), "fit rate %.4f", r.rate_fit);
    CHECK(near(r.accel, 0.4f, 0.005f), "accel %.4f", r.accel);
  }
  {
    Result r = run(hourly(1010.0f, 1011.0f, 1011.2f, 1010.4f));
    CHECK(r.reversals == 1, "one reversal, got %d", r.reversals);
  }
  {  // two turns: the shape is named by the last one
    Result r = run({ { H - 3 * 3600, 1010.0f }, { H - 2 * 3600, 1011.0f }, { H - 3600, 1010.0f }, { H - 1800, 1011.0f },
                     { H, 1010.2f } });
    CHECK(r.reversals == 3 && r.pattern == Pattern::RiseThenFall, "zigzag: %d reversals, %s", r.reversals,
          patternName(r.pattern));
  }

  // ---- The arrow bands, Davis: under 0.02 inHg (0.68 hPa) steady, to 0.06 inHg (2.03 hPa) slowly, then rapidly ----
  CHECK(run(hourly(1010.0f, 1010.2f, 1010.5f, 1010.7f)).arrow == 1, "0.7 is rising slowly");
  CHECK(run(hourly(1010.0f, 1010.2f, 1010.4f, 1010.6f)).arrow == 0, "0.6 is steady");
  CHECK(run(hourly(1010.0f, 1009.8f, 1009.6f, 1009.3f)).arrow == -1, "-0.7 is falling slowly");
  CHECK(run(hourly(1010.0f, 1010.7f, 1011.4f, 1012.0f)).arrow == 1, "2.0 is still slowly");
  CHECK(run(hourly(1010.0f, 1010.7f, 1011.4f, 1012.1f)).arrow == 2, "2.1 is rising rapidly");
  CHECK(run(hourly(1010.0f, 1009.3f, 1008.6f, 1007.9f)).arrow == -2, "-2.1 is falling rapidly");
  CHECK(near(Config().arrow_steady, 0.677f, 0.001f) && near(Config().arrow_fast, 2.032f, 0.001f), "Davis in hPa");
  {
    Config c;
    c.arrow_steady = 1.0f;
    c.arrow_fast = 3.0f;
    CHECK(run(hourly(1010.0f, 1010.4f, 1010.7f, 1011.0f), NOW, c).arrow == 1, "configurable bands");
  }

  // ---- Data problems ----
  {  // the next hour is a forecast: never used
    auto s = hourly(1008.0f, 1009.0f, 1010.0f, 1011.0f);
    s.push_back({ H + 3600, 1030.0f });
    Result r = run(s);
    CHECK(r.valid && near(r.change, 3.0f) && r.samples == 4, "forecast ignored: change %.2f, %d samples", r.change,
          r.samples);
  }
  {  // the hour before the window is not part of it
    auto s = hourly(1008.0f, 1009.0f, 1010.0f, 1011.0f);
    s.insert(s.begin(), { H - 4 * 3600, 990.0f });
    Result r = run(s);
    CHECK(near(r.change, 3.0f) && r.samples == 4 && r.pattern == Pattern::RiseSteadily, "older hour ignored");
  }
  {  // a missing hour: three values, the step across the gap is two hours long
    Result r = run({ { H - 3 * 3600, 1008.0f }, { H - 3600, 1010.0f }, { H, 1011.0f } });
    CHECK(r.valid && r.samples == 3 && near(r.rates[0], 1.0f) && near(r.rates[1], 1.0f), "gap: rates %.2f %.2f",
          r.rates[0], r.rates[1]);
    CHECK(r.pattern == Pattern::RiseSteadily, "gap: %s", patternName(r.pattern));
  }
  {  // only the two ends: the change and arrow, no shape
    Result r = run({ { H - 3 * 3600, 1008.0f }, { H, 1011.0f } });
    CHECK(r.valid && r.arrow == 2 && r.pattern == Pattern::Unknown, "ends only: %s", patternName(r.pattern));
  }
  {  // duplicate timestamps are one instant: averaged, not counted twice
    auto s = hourly(1008.0f, 1009.0f, 1010.0f, 1011.0f);
    s.push_back({ H - 3600, 1010.2f });
    Result r = run(s);
    CHECK(r.samples == 4 && near(r.rates[1], 1.1f) && near(r.rates[2], 0.9f), "duplicates: %d samples, rates %.2f %.2f",
          r.samples, r.rates[1], r.rates[2]);
  }
  {  // stale: the newest value is two hours old
    Result r = run(hourly(1008.0f, 1009.0f, 1010.0f, 1011.0f), H + 2 * 3600);
    CHECK(!r.valid, "stale data must not give a trend");
  }
  {  // no value near 3 hours back: no trend rather than a shorter one
    Result r = run({ { H - 2 * 3600, 1009.0f }, { H - 3600, 1010.0f }, { H, 1011.0f } });
    CHECK(!r.valid, "a 2-hour window must not pass as 3 hours");
  }
  {  // irregular times: a steady 1 hPa/h rise read at odd minutes
    std::vector<Sample> s;
    for (int64_t mins : { -180, -140, -70, 0 }) s.push_back({ H + mins * 60, (float)(1010.0 + mins / 60.0) });
    Result r = run(s);
    CHECK(r.valid && near(r.change, 3.0f, 0.02f), "irregular: change %.3f", r.change);
    CHECK(near(r.rate_fit, 1.0f, 0.02f) && near(r.accel, 0.0f, 0.02f), "irregular: fit %.3f, accel %.3f", r.rate_fit,
          r.accel);
    CHECK(r.pattern == Pattern::RiseSteadily, "irregular: %s", patternName(r.pattern));
  }
  {  // the oldest value is 10 minutes off 3 hours: the real change, scaled to 3 hours (no interpolated value)
    Result r = run({ { H - 170 * 60, 1009.0f }, { H - 7200, 1009.8333f }, { H - 3600, 1010.8333f }, { H, 1011.8333f } });
    CHECK(r.valid && near(r.change, 3.0f, 0.02f), "scaled change %.3f", r.change);
  }
  {  // bad values are dropped
    auto s = hourly(1008.0f, NAN, 1010.0f, 1011.0f);
    s.push_back({ H - 1800, 0.0f });
    s.push_back({ H - 900, 2000.0f });
    Result r = run(s);
    CHECK(r.valid && r.samples == 3 && r.pattern == Pattern::RiseSteadily, "bad values: %d samples, %s", r.samples,
          patternName(r.pattern));
  }
  {  // input order does not matter
    auto s = hourly(1008.0f, 1008.3f, 1009.0f, 1010.2f);
    std::vector<Sample> u = { s[2], s[0], s[3], s[1] };
    Result a = run(s), b = run(u);
    CHECK(a.pattern == b.pattern && near(a.change, b.change) && near(a.accel, b.accel), "unsorted input");
  }
  {  // nothing at all
    Result r = analyze(nullptr, 0, NOW);
    CHECK(!r.valid && r.pattern == Pattern::Unknown, "empty input");
  }

  std::printf("%d checks, %d failed\n", checks, failures);
  return failures ? 1 : 0;
}
