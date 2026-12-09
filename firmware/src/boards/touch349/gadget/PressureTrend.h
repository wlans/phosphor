#pragma once

// Pressure tendency over the last 3 hours, from sea-level pressure values (hPa) with their own timestamps: Open-Meteo's
// 15-minute series on the device, hourly values work the same. It gives the weather page's arrow (five steps, from the
// 3-hour change, in the bands Davis Instruments weather stations use) and, for the log and later use, the shape of the
// change in the nine classes of the WMO "characteristic of pressure tendency" (code table 0200).
// Pure C++, no Arduino: the firmware and the host test (firmware/test/pressure_trend_test.cpp) include the same file.
//
// How it works:
//   1. Clean the samples: drop non-numbers, values outside 870..1090 hPa and anything later than "now" (forecasts),
//      sort by time, merge equal timestamps (their mean: one instant, not two readings).
//   2. Window: the newest sample must be at most 90 minutes old (else the data is stale). The window starts at the
//      sample nearest to 3 hours before it, which must be within 15 minutes of that. No value is interpolated: the
//      change is between two real hourly values, scaled to exactly 3 hours when the ends are a few minutes off.
//   3. Rates between consecutive samples (hPa/h, by their real time difference, so a missing value is a longer step),
//      and the three hourly rates: between the samples nearest each whole hour back from the newest (within 20 minutes).
//      A 15-minute step is too short to be a rate on its own: one 0.1 hPa rounding step in it reads as 0.4 hPa/h.
//   4. A quadratic least-squares fit p(x) = a + b x + c x^2 over the window, x in hours before the newest sample:
//      the rate at the end is b and the acceleration 2c. With the four hourly values it has one spare degree of
//      freedom, with the 13 quarter-hour values ten, so one jumpy value moves it less than it moves the raw steps.
//   5. Shape, in this order:
//        a reversal: the values go one way and then the other by at least sig_move each (a zigzag filter on the real
//          values, not on the fit, so smoothing cannot hide it): rising then falling, or falling then rising;
//        steady: the 3-hour change is under sig_move;
//        otherwise rising or falling, and how the rate changed: faster or slower only when both the fit (2c x span)
//          and the real rates (the last hourly rate minus the first) changed by sig_rate or more the same way; else
//          steadily.
//   The arrow uses only the 3-hour change, in Davis's bands: under 0.02 inHg (0.68 hPa) either way steady, up to
//   0.06 inHg (2.03 hPa) rising or falling slowly, more rising or falling rapidly.
//
// The significance levels come from the data, not from the WMO: Open-Meteo gives pressure to 0.1 hPa, so a single
// value can be off by 0.05 and a one-hour step by 0.1; sig_move (0.3 hPa) and sig_rate (0.3 hPa/h) are three times
// that, so rounding alone never makes a reversal or an acceleration. This is model data, not a barometer, and the
// WMO automated procedure is not followed step by step: the classes follow code table 0200, the method does not claim
// to be the WMO one. Open-Meteo has real 15-minute model output for North America and Central Europe; elsewhere its
// 15-minute values are interpolated from the hourly ones, which adds no information but does no harm here: the change,
// the hourly rates and the reversals read the same, and a fit to straight pieces between the hours stays close.

#include <cmath>
#include <cstdint>

namespace ptrend {

// Numbered as the WMO code figures they correspond to (code table 0200), with the two reversals named by their shape;
// wmoCode() gives the code figure, which for a reversal also depends on where the pressure ended.
enum class Pattern : int8_t {
  Unknown = -1,
  RiseThenFall = 0,
  RiseSlowing = 1,
  RiseSteadily = 2,
  RiseFaster = 3,
  Steady = 4,
  FallThenRise = 5,
  FallSlowing = 6,
  FallSteadily = 7,
  FallFaster = 8,
};

struct Sample {
  int64_t t;  // unix seconds
  float hpa;
};

constexpr float HPA_PER_INHG = 33.8639f;

struct Config {
  float arrow_steady = 0.02f * HPA_PER_INHG;  // 0.68 hPa in 3 h: a smaller change either way shows the steady arrow
  float arrow_fast = 0.06f * HPA_PER_INHG;    // 2.03 hPa in 3 h: this much or more shows the double chevron
  float sig_move = 0.3f;      // hPa: a smaller 3-hour change is a steady shape, a smaller leg is no reversal
  float sig_rate = 0.3f;      // hPa/h: a smaller change of the rate is no acceleration
};

constexpr int64_t WINDOW_S = 3 * 3600;
constexpr int64_t END_TOL_S = 15 * 60;   // the oldest sample may be this far from exactly 3 hours back
constexpr int64_t STALE_S = 90 * 60;     // the newest sample may be this old
constexpr int64_t MAX_GAP_S = 2 * 3600 + END_TOL_S;  // a longer gap leaves too little to see a shape
constexpr int64_t HOUR_TOL_S = 20 * 60;  // a sample this near a whole hour back stands for it in the hourly rates
constexpr int MAX_SAMPLES = 24;

struct Result {
  bool valid = false;      // the 3-hour change (and so the arrow) is known
  float change = 0;        // hPa over 3 h
  float rates[MAX_SAMPLES] = {};  // hPa/h between consecutive samples in the window, oldest first
  int n_rates = 0;
  float hourly[3] = {};    // hPa/h over each of the three hours, oldest first
  int n_hourly = 0;        // 3, or 0 when a whole hour has no sample near it
  float rate_recent = 0;   // the last hour's rate (the newest step's when there are no hourly rates)
  float rate_fit = 0;      // hPa/h at the newest sample, from the quadratic fit
  float accel = 0;         // hPa/h^2, from the fit
  bool fitted = false;
  int reversals = 0;       // significant changes of direction
  int samples = 0;         // in the window
  Pattern pattern = Pattern::Unknown;
  int8_t arrow = 0;        // -2 falling fast, -1 falling, 0 steady, 1 rising, 2 rising fast
};

inline int8_t arrowFor(float change, const Config &cfg)
{
  if (change >= cfg.arrow_fast) return 2;
  if (change >= cfg.arrow_steady) return 1;
  if (change <= -cfg.arrow_fast) return -2;
  if (change <= -cfg.arrow_steady) return -1;
  return 0;
}

// The WMO code figure (code table 0200): a rise then fall ending at or above the start is 0, below it 8 ("increasing,
// then decreasing; lower than 3 hours ago"); a fall then rise ending at or below the start is 5, above it 3.
inline int wmoCode(const Result &r)
{
  switch (r.pattern) {
    case Pattern::Unknown: return -1;
    case Pattern::RiseThenFall: return r.change >= 0 ? 0 : 8;
    case Pattern::FallThenRise: return r.change <= 0 ? 5 : 3;
    default: return (int)r.pattern;
  }
}

inline const char *patternName(Pattern p)
{
  switch (p) {
    case Pattern::RiseThenFall: return "rising, then falling";
    case Pattern::RiseSlowing: return "rising at a decreasing rate";
    case Pattern::RiseSteadily: return "rising steadily";
    case Pattern::RiseFaster: return "rising at an increasing rate";
    case Pattern::Steady: return "steady";
    case Pattern::FallThenRise: return "falling, then rising";
    case Pattern::FallSlowing: return "falling at a decreasing rate";
    case Pattern::FallSteadily: return "falling steadily";
    case Pattern::FallFaster: return "falling at an increasing rate";
    default: return "unknown";
  }
}

// Fit p = a + b x + c x^2 by least squares; x centred on its mean for a well conditioned system. Returns false when
// the points do not fix a parabola (fewer than three distinct times).
inline bool fitQuadratic(const double *x, const double *y, int n, double &rate_at0, double &accel)
{
  if (n < 3) return false;
  double xm = 0;
  for (int i = 0; i < n; i++) xm += x[i];
  xm /= n;
  double s0 = n, s1 = 0, s2 = 0, s3 = 0, s4 = 0, t0 = 0, t1 = 0, t2 = 0;
  for (int i = 0; i < n; i++) {
    double u = x[i] - xm, u2 = u * u;
    s1 += u; s2 += u2; s3 += u2 * u; s4 += u2 * u2;
    t0 += y[i]; t1 += u * y[i]; t2 += u2 * y[i];
  }
  // | s0 s1 s2 | |a|   |t0|
  // | s1 s2 s3 | |b| = |t1|   solved by Cramer's rule
  // | s2 s3 s4 | |c|   |t2|
  auto det3 = [](double a, double b, double c, double d, double e, double f, double g, double h, double i) {
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
  };
  double D = det3(s0, s1, s2, s1, s2, s3, s2, s3, s4);
  if (std::fabs(D) < 1e-9) return false;
  double B = det3(s0, t0, s2, s1, t1, s3, s2, t2, s4) / D;
  double C = det3(s0, s1, t0, s1, s2, t1, s2, s3, t2) / D;
  rate_at0 = B + 2 * C * (0 - xm);  // d/dx at x = 0 (the newest sample)
  accel = 2 * C;
  return true;
}

// samples: in any order, may hold forecasts, gaps, duplicates and bad values. now: unix seconds of the reading the
// screen shows (no sample after it is used).
inline Result analyze(const Sample *in, int n, int64_t now, const Config &cfg = Config())
{
  Result r;
  Sample s[MAX_SAMPLES];
  int m = 0;
  for (int i = 0; i < n && m < MAX_SAMPLES; i++) {
    float p = in[i].hpa;
    if (!std::isfinite(p) || p < 870.0f || p > 1090.0f || in[i].t > now) continue;
    s[m++] = in[i];
  }
  for (int i = 1; i < m; i++) {  // insertion sort by time
    Sample v = s[i];
    int j = i - 1;
    while (j >= 0 && s[j].t > v.t) { s[j + 1] = s[j]; j--; }
    s[j + 1] = v;
  }
  int k = 0;  // merge equal timestamps
  for (int i = 0; i < m;) {
    int j = i;
    double sum = 0;
    while (j < m && s[j].t == s[i].t) sum += s[j++].hpa;
    s[k].t = s[i].t;
    s[k++].hpa = (float)(sum / (j - i));
    i = j;
  }
  m = k;
  if (!m) return r;
  const Sample &end = s[m - 1];
  if (now - end.t > STALE_S) return r;

  int first = -1;  // the sample nearest to 3 hours before the newest
  int64_t best = END_TOL_S + 1;
  for (int i = 0; i < m - 1; i++) {
    int64_t d = s[i].t - (end.t - WINDOW_S);
    if (d < 0) d = -d;
    if (d < best) { best = d; first = i; }
  }
  if (first < 0) return r;

  const Sample *w = s + first;
  int wn = m - first;
  double span_h = (end.t - w[0].t) / 3600.0;
  r.samples = wn;
  r.change = (float)((end.hpa - w[0].hpa) * 3.0 / span_h);
  r.arrow = arrowFor(r.change, cfg);
  r.valid = true;

  bool gap = false;
  for (int i = 1; i < wn; i++) {
    double dt = (w[i].t - w[i - 1].t) / 3600.0;
    r.rates[r.n_rates++] = (float)((w[i].hpa - w[i - 1].hpa) / dt);
    if (w[i].t - w[i - 1].t > MAX_GAP_S) gap = true;
  }
  r.rate_recent = r.n_rates ? r.rates[r.n_rates - 1] : 0;

  int mark[4];  // the samples nearest end - 3 h, - 2 h, - 1 h and end
  bool marks = true;
  for (int j = 0; j < 4 && marks; j++) {
    int64_t at = end.t - (3 - j) * 3600;
    mark[j] = -1;
    int64_t bd = HOUR_TOL_S + 1;
    for (int i = 0; i < wn; i++) {
      int64_t d = w[i].t - at;
      if (d < 0) d = -d;
      if (d < bd) { bd = d; mark[j] = i; }
    }
    if (mark[j] < 0 || (j && mark[j] <= mark[j - 1])) marks = false;
  }
  if (marks) {
    for (int j = 1; j < 4; j++) {
      const Sample &a = w[mark[j - 1]], &b = w[mark[j]];
      r.hourly[j - 1] = (float)((b.hpa - a.hpa) / ((b.t - a.t) / 3600.0));
    }
    r.n_hourly = 3;
    r.rate_recent = r.hourly[2];
  }
  if (wn < 3 || gap) return r;  // the change and arrow stand; too few values for a shape

  double x[MAX_SAMPLES], y[MAX_SAMPLES], rate0 = 0, acc = 0;
  for (int i = 0; i < wn; i++) {
    x[i] = (w[i].t - end.t) / 3600.0;
    y[i] = w[i].hpa;
  }
  r.fitted = fitQuadratic(x, y, wn, rate0, acc);
  r.rate_fit = (float)rate0;
  r.accel = (float)acc;

  // Zigzag over the real values: a direction counts once the values moved sig_move from the last turning point, and
  // a reversal once they moved sig_move back. Smaller wiggles are noise.
  const double R = cfg.sig_move;
  int dir = 0;
  double hi = w[0].hpa, lo = w[0].hpa, ext = w[0].hpa;
  for (int i = 1; i < wn; i++) {
    double p = w[i].hpa;
    if (dir == 0) {
      if (p > hi) hi = p;
      if (p < lo) lo = p;
      if (p - lo >= R - 1e-6) { dir = 1; ext = p; }
      else if (hi - p >= R - 1e-6) { dir = -1; ext = p; }
    } else if (dir > 0) {
      if (p > ext) ext = p;
      else if (ext - p >= R - 1e-6) { dir = -1; ext = p; r.reversals++; }
    } else {
      if (p < ext) ext = p;
      else if (p - ext >= R - 1e-6) { dir = 1; ext = p; r.reversals++; }
    }
  }

  if (r.reversals > 0) {
    r.pattern = dir < 0 ? Pattern::RiseThenFall : Pattern::FallThenRise;  // named by the last turn
  } else if (std::fabs(r.change) < cfg.sig_move) {
    r.pattern = Pattern::Steady;
  } else {
    int d = r.change > 0 ? 1 : -1;
    double fit_dr = r.fitted ? acc * span_h : 0;            // change of the rate across the window, from the fit
    double real_dr = r.n_hourly ? r.hourly[2] - r.hourly[0]          // and from the real hourly rates
                                : r.rates[r.n_rates - 1] - r.rates[0];
    double S = cfg.sig_rate - 1e-6;
    if (r.fitted && d * fit_dr >= S && d * real_dr >= S) {
      r.pattern = d > 0 ? Pattern::RiseFaster : Pattern::FallFaster;
    } else if (r.fitted && d * fit_dr <= -S && d * real_dr <= -S) {
      r.pattern = d > 0 ? Pattern::RiseSlowing : Pattern::FallSlowing;
    } else {
      r.pattern = d > 0 ? Pattern::RiseSteadily : Pattern::FallSteadily;
    }
  }
  return r;
}

}  // namespace ptrend
