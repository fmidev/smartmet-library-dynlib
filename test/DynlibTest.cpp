#include "Dynlib.h"

#include <boost/test/included/unit_test.hpp>
#include <macgyver/Matrix.h>

#include <algorithm>
#include <cmath>
#include <csignal>
#include <stdexcept>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <limits>
#include <utility>
#include <vector>

using namespace boost::unit_test;

test_suite* init_unit_test_suite(int /*argc*/, char* /*argv*/[])
{
  const char* name = "Dynlib tests";
  unit_test_log.set_threshold_level(log_messages);
  framework::master_test_suite().p_name.value = name;
  return NULL;
}

namespace
{
// Synthetic "cold front" field: tanh step across the y = x diagonal,
// 10 K total swing, transition width of a few cells.
Fmi::Matrix<double> syntheticFrontField(int nx, int ny)
{
  Fmi::Matrix<double> f(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double d = (static_cast<double>(i) - static_cast<double>(j)) * 0.25;
      f(i, j) = 280.0 + 5.0 * std::tanh(d);
    }
  return f;
}

// Synthetic "jet stream": bell-shaped zonal wind peak centred on
// j0 with half-width scale, peak strength peak m/s.
Fmi::Matrix<double> syntheticJetU(int nx, int ny, double j0, double scale, double peak)
{
  Fmi::Matrix<double> u(nx, ny);
  for (int j = 0; j < ny; ++j)
  {
    const double dy_j = (j - j0) / scale;
    const double row = peak * std::exp(-dy_j * dy_j);
    for (int i = 0; i < nx; ++i)
      u(i, j) = row;
  }
  return u;
}

Fmi::Matrix<double> uniform(int nx, int ny, double value)
{
  Fmi::Matrix<double> m(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      m(i, j) = value;
  return m;
}

// Run a detection in a child process and return its exit code (128 + signal if it was killed).
// The upstream Fortran ends the process with `stop 1` on some inputs; run in the test process
// that would end the whole test program instead of failing one test.
template <typename Function>
int exitCodeInChild(Function&& function)
{
  fflush(nullptr);
  const pid_t pid = fork();
  if (pid < 0)
    return -1;
  if (pid == 0)
  {
    // Default signal handling instead of that of the test framework, which would report the
    // crash and go on with the rest of the tests in the child
    for (int sig : {SIGSEGV, SIGBUS, SIGFPE, SIGILL, SIGABRT, SIGALRM})
      signal(sig, SIG_DFL);
    alarm(120);  // never hang the suite
    try
    {
      function();
    }
    catch (...)
    {
      _exit(2);
    }
    _exit(0);
  }
  int status = 0;
  if (waitpid(pid, &status, 0) != pid)
    return -1;
  if (WIFEXITED(status))
    return WEXITSTATUS(status);
  return 128 + (WIFSIGNALED(status) ? WTERMSIG(status) : 0);
}

// 25 km double grid spacing, suitable for a mid-latitude mesoscale grid.
Fmi::Matrix<double> regularGridSpacing(int nx, int ny)
{
  return uniform(nx, ny, 50000.0);
}

std::size_t totalPoints(const std::vector<Fmi::Dynlib::LineFeature>& lines)
{
  std::size_t n = 0;
  for (const auto& l : lines)
    n += l.points.size();
  return n;
}

std::size_t totalPoints(const std::vector<Fmi::Dynlib::FrontLine>& lines)
{
  std::size_t n = 0;
  for (const auto& l : lines)
    n += l.points.size();
  return n;
}
}  // namespace

// ---------------------------------------------------------------------------
// Front detection
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(fronts_maxgrad_synthetic_step)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxGrad: synthetic diagonal step]");

  const int n = 80;
  const auto field = syntheticFrontField(n, n);
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 1;

  const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " front line(s), "
                                    << totalPoints(lines) << " points total");

  BOOST_REQUIRE(!lines.empty());
  BOOST_REQUIRE(totalPoints(lines) > 10u);

  std::size_t near_diag = 0;
  const auto total = totalPoints(lines);
  for (const auto& l : lines)
    for (const auto& p : l.points)
      if (std::abs(p.i - p.j) < 4.0)
        ++near_diag;
  BOOST_CHECK_MESSAGE(near_diag > total / 2,
                      "most front points should lie near the y=x boundary; got "
                          << near_diag << " of " << total);
}

// Point coordinates are 0-based grid indices: j is the row and i the column. A non-square grid
// tells the two apart.

BOOST_AUTO_TEST_CASE(fronts_maxgrad_point_coordinates)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxGrad: point coordinates on a non-square grid]");

  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 1;

  {
    // Front along the row direction between rows 12 and 13 on a wide grid
    const int nx = 120;
    const int ny = 40;
    Fmi::Matrix<double> field(nx, ny);
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        field(i, j) = 280.0 + 5.0 * std::tanh((j - 12.5) * 0.25);
    const auto u = uniform(nx, ny, 0.0);
    const auto v = uniform(nx, ny, 15.0);
    const auto dx = regularGridSpacing(nx, ny);
    const auto dy = regularGridSpacing(nx, ny);

    const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts);
    BOOST_REQUIRE_EQUAL(lines.size(), 1u);
    BOOST_REQUIRE(lines[0].points.size() > 100u);
    double min_i = nx;
    double max_i = 0;
    for (const auto& p : lines[0].points)
    {
      BOOST_CHECK_SMALL(p.j - 12.5, 0.01);
      min_i = std::min(min_i, p.i);
      max_i = std::max(max_i, p.i);
    }
    // The detector skips the edge columns
    BOOST_CHECK_CLOSE(min_i, 1.0, 0.01);
    BOOST_CHECK_CLOSE(max_i, nx - 2.0, 0.01);
  }

  {
    // Front along the column direction between columns 12 and 13 on a tall grid
    const int nx = 40;
    const int ny = 120;
    Fmi::Matrix<double> field(nx, ny);
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        field(i, j) = 280.0 + 5.0 * std::tanh((i - 12.5) * 0.25);
    const auto u = uniform(nx, ny, 15.0);
    const auto v = uniform(nx, ny, 0.0);
    const auto dx = regularGridSpacing(nx, ny);
    const auto dy = regularGridSpacing(nx, ny);

    const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts);
    BOOST_REQUIRE_EQUAL(lines.size(), 1u);
    BOOST_REQUIRE(lines[0].points.size() > 100u);
    double min_j = ny;
    double max_j = 0;
    for (const auto& p : lines[0].points)
    {
      BOOST_CHECK_SMALL(p.i - 12.5, 0.01);
      min_j = std::min(min_j, p.j);
      max_j = std::max(max_j, p.j);
    }
    BOOST_CHECK_CLOSE(min_j, 1.0, 0.01);
    BOOST_CHECK_CLOSE(max_j, ny - 2.0, 0.01);
  }
}

// The single list line detectors use the same point decoding

BOOST_AUTO_TEST_CASE(jet_axes_point_coordinates)
{
  BOOST_TEST_MESSAGE("+ [detectJetAxesFFThres: point coordinates on a non-square grid]");
  const int nx = 120;
  const int ny = 40;
  const auto u = syntheticJetU(nx, ny, 12.0, 6.0, 50.0);
  const auto v = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  const auto lines = Fmi::Dynlib::detectJetAxesFFThres(u, v, dx, dy);
  BOOST_REQUIRE_EQUAL(lines.size(), 1u);
  BOOST_REQUIRE(lines[0].points.size() > 100u);
  for (const auto& p : lines[0].points)
  {
    BOOST_CHECK_SMALL(p.j - 12.0, 0.6);
    BOOST_CHECK(p.i >= 0.0 && p.i <= nx - 1.0);
  }
}

BOOST_AUTO_TEST_CASE(fronts_maxgrad_flat_field_empty)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxGrad: flat field -> empty]");
  const int n = 40;
  const auto field = uniform(n, n, 280.0);
  const auto u = uniform(n, n, 10.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);
  const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy);
  BOOST_CHECK(lines.empty());
}

BOOST_AUTO_TEST_CASE(fronts_maxcurv_synthetic_step)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxCurv: synthetic diagonal step]");
  const int n = 80;
  const auto field = syntheticFrontField(n, n);
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 1;

  const auto lines = Fmi::Dynlib::detectFrontsMaxCurv(field, u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " front line(s), "
                                    << totalPoints(lines) << " points total");

  // MaxCurv places fronts at the leading edge of a gradient zone; on a
  // perfectly symmetric tanh step the extremum may be too weak under
  // default thresholds. Accept zero OR a diagonal result.
  if (!lines.empty())
  {
    BOOST_CHECK(totalPoints(lines) > 5u);
  }
}

BOOST_AUTO_TEST_CASE(fronts_maxcurv_negative_intensity_threshold)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxCurv: a negative intensity threshold is applied]");
  const int n = 80;
  const auto field = syntheticFrontField(n, n);
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 1;
  const auto lines = Fmi::Dynlib::detectFrontsMaxCurv(field, u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  default threshold: " << totalPoints(lines) << " points");
  BOOST_REQUIRE(!lines.empty());

  // The front intensity must be below the threshold, a strongly negative one rejects all
  opts.intensity_threshold = -1.0e6;
  const auto none = Fmi::Dynlib::detectFrontsMaxCurv(field, u, v, dx, dy, opts);
  BOOST_CHECK_EQUAL(totalPoints(none), 0u);
}

// ---------------------------------------------------------------------------
// Jet axes
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(jet_axes_smoke_test)
{
  BOOST_TEST_MESSAGE("+ [detectJetAxes: synthetic zonal jet smoke test]");

  // The jetaxis algorithm masks candidates via a second-derivative
  // intensity threshold whose scale is tuned against ERA5; it often
  // returns nothing on idealised synthetic grids. The purpose of this
  // test is to confirm the C-to-Fortran plumbing runs cleanly, returns
  // well-formed output, and — for any line it does find — points fall
  // inside the grid bounds.
  const int n = 80;
  const auto u = syntheticJetU(n, n, 40.0, 5.0, 60.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::LineOptions opts;
  opts.smoothing_passes = 1;

  const auto lines = Fmi::Dynlib::detectJetAxes(u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " jet axis/axes, "
                                    << totalPoints(lines) << " points total");

  for (const auto& l : lines)
    for (const auto& p : l.points)
    {
      BOOST_CHECK(p.i >= 0.0 && p.i < static_cast<double>(n));
      BOOST_CHECK(p.j >= 0.0 && p.j < static_cast<double>(n));
    }
}

BOOST_AUTO_TEST_CASE(jet_axes_calm_is_empty)
{
  BOOST_TEST_MESSAGE("+ [detectJetAxes: zero wind -> empty]");
  const int n = 40;
  const auto u = uniform(n, n, 0.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);
  const auto lines = Fmi::Dynlib::detectJetAxes(u, v, dx, dy);
  BOOST_CHECK(lines.empty());
}

// ---------------------------------------------------------------------------
// Convergence / deformation / vorticity lines
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(convergence_lines_smoke_test)
{
  BOOST_TEST_MESSAGE("+ [detectConvergenceLines: colliding flow smoke test]");

  // The upstream comment on convline flags it as "not sufficiently
  // tested for general applicability", so this is purely a plumbing
  // test: ensure execution succeeds and any output is well-formed.
  const int n = 60;
  Fmi::Matrix<double> u(n, n);
  Fmi::Matrix<double> v(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
    {
      u(i, j) = (i < n / 2 ? 10.0 : -10.0);
      v(i, j) = 0.0;
    }
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::LineOptions opts;
  opts.smoothing_passes = 2;

  const auto lines = Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " line(s), "
                                    << totalPoints(lines) << " pts");
  for (const auto& l : lines)
    for (const auto& p : l.points)
    {
      BOOST_CHECK(p.i >= 0.0 && p.i < static_cast<double>(n));
      BOOST_CHECK(p.j >= 0.0 && p.j < static_cast<double>(n));
    }
}

// Colliding flow in the y direction: the divergence varies only in y, which upstream handles as
// a degenerate case (zero eigenvector, NaN positions that were then used as array indices).
// The detection must not crash, and it must find the mirror image of the line found for the
// same flow in the x direction.

BOOST_AUTO_TEST_CASE(convergence_lines_along_row)
{
  BOOST_TEST_MESSAGE("+ [detectConvergenceLines: colliding flow in y direction]");

  const int n = 60;
  Fmi::Matrix<double> v(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      v(i, j) = (j < n / 2 ? 10.0 : -10.0);
  const auto u = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::LineOptions opts;
  opts.smoothing_passes = 2;

  const int code =
      exitCodeInChild([&]() { Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts); });
  BOOST_REQUIRE_EQUAL(code, 0);

  const auto lines = Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " line(s), " << totalPoints(lines)
                                    << " pts");
  for (const auto& l : lines)
    for (const auto& p : l.points)
    {
      BOOST_CHECK(p.i >= 0.0 && p.i < static_cast<double>(n));
      BOOST_CHECK(p.j >= 0.0 && p.j < static_cast<double>(n));
    }

  // The same flow in the x direction
  Fmi::Matrix<double> ux(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      ux(i, j) = (i < n / 2 ? 10.0 : -10.0);
  const auto mirror = Fmi::Dynlib::detectConvergenceLines(ux, u, dx, dy, opts);
  BOOST_REQUIRE(!mirror.empty());
  BOOST_REQUIRE_EQUAL(lines.size(), mirror.size());
  BOOST_CHECK_EQUAL(totalPoints(lines), totalPoints(mirror));
  std::vector<std::pair<double, double>> a;
  std::vector<std::pair<double, double>> b;
  for (std::size_t k = 0; k < lines.size(); ++k)
  {
    for (const auto& p : lines[k].points)
      a.emplace_back(p.i, p.j);
    for (const auto& p : mirror[k].points)
      b.emplace_back(p.j, p.i);
  }
  std::sort(a.begin(), a.end());
  std::sort(b.begin(), b.end());
  BOOST_REQUIRE_EQUAL(a.size(), b.size());
  for (std::size_t k = 0; k < a.size(); ++k)
  {
    BOOST_CHECK_CLOSE(a[k].first, b[k].first, 1e-6);
    BOOST_CHECK_CLOSE(a[k].second, b[k].second, 1e-6);
  }
}

// A convergence line between grid columns must be located where the convergence is largest.
// The second derivatives that locate the maximum between grid points were divided by the square
// of the double grid spacing, which scattered the points around it.

BOOST_AUTO_TEST_CASE(convergence_line_position)
{
  BOOST_TEST_MESSAGE("+ [detectConvergenceLines: position of a line between columns]");

  const int n = 60;
  const double centre = 30.3;
  Fmi::Matrix<double> u(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      u(i, j) = -10.0 * std::tanh((i - centre) / 3.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  const auto lines = Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy);
  BOOST_REQUIRE_EQUAL(lines.size(), 1U);
  double lo = n;
  double hi = -1;
  for (const auto& p : lines[0].points)
  {
    lo = std::min(lo, p.i);
    hi = std::max(hi, p.i);
  }
  BOOST_TEST_MESSAGE("  " << lines[0].points.size() << " points in columns " << lo << " - "
                          << hi);
  BOOST_CHECK(lo > centre - 0.05);
  BOOST_CHECK(hi < centre + 0.05);
}

// smoothing_passes smooths the winds of the convergence, deformation and vorticity lines and jet
// axes when it is positive; the default (negative) and 0 leave them unsmoothed, as upstream does
// (upstream commented its smoothing out for them)

BOOST_AUTO_TEST_CASE(line_detection_smoothing_passes)
{
  BOOST_TEST_MESSAGE("+ [detectConvergenceLines, detectJetAxes: smoothing_passes]");

  const int n = 60;
  Fmi::Matrix<double> u(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      u(i, j) = -10.0 * std::tanh((i - 30.3) / 2.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  auto peak = [](const std::vector<Fmi::Dynlib::LineFeature>& lines)
  {
    double ret = 0;
    for (const auto& l : lines)
      for (const auto& p : l.points)
        ret = std::max(ret, std::abs(p.value));
    return ret;
  };

  Fmi::Dynlib::LineOptions opts;
  const double unsmoothed = peak(Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts));
  opts.smoothing_passes = 0;
  BOOST_CHECK_EQUAL(peak(Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts)), unsmoothed);
  opts.smoothing_passes = 10;
  const double smoothed = peak(Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts));
  BOOST_TEST_MESSAGE("  convergence peak " << unsmoothed << ", smoothed " << smoothed);
  BOOST_CHECK(smoothed > 0.0);
  BOOST_CHECK(smoothed < 0.9 * unsmoothed);

  // Jet axes with the wind speed threshold were already smoothed by upstream, also by default
  // (the grid of jet_axes_point_coordinates)
  const auto ju = syntheticJetU(120, 40, 12.0, 6.0, 50.0);
  const auto jv = uniform(120, 40, 0.0);
  const auto jdx = regularGridSpacing(120, 40);
  opts = Fmi::Dynlib::LineOptions();
  const double jet = peak(Fmi::Dynlib::detectJetAxesFFThres(ju, jv, jdx, jdx, opts));
  opts.smoothing_passes = 10;
  const double smoothed_jet = peak(Fmi::Dynlib::detectJetAxesFFThres(ju, jv, jdx, jdx, opts));
  BOOST_TEST_MESSAGE("  jet peak " << jet << ", smoothed " << smoothed_jet);
  BOOST_CHECK(jet > 0.0);
  BOOST_CHECK(smoothed_jet > 0.0);
  BOOST_CHECK(smoothed_jet != jet);
}

BOOST_AUTO_TEST_CASE(deformation_lines_smoke_test)
{
  BOOST_TEST_MESSAGE("+ [detectDeformationLines: smoke test]");
  const int n = 40;
  const auto u = uniform(n, n, 5.0);
  const auto v = uniform(n, n, 5.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);
  const auto lines = Fmi::Dynlib::detectDeformationLines(u, v, dx, dy);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " deformation line(s)");
  // Uniform wind has zero deformation; expect empty output.
  BOOST_CHECK(lines.empty());
}

BOOST_AUTO_TEST_CASE(vorticity_and_trough_lines_alias)
{
  BOOST_TEST_MESSAGE("+ [detectTroughAxes vs detectVorticityLines equivalence]");

  const int n = 60;
  // Cyclonic shear: u increases with j -> negative dU/dy = positive relative vorticity.
  Fmi::Matrix<double> u(n, n);
  const auto v = uniform(n, n, 0.0);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      u(i, j) = 5.0 * (j - n / 2.0) / (n / 2.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  const auto a = Fmi::Dynlib::detectVorticityLines(u, v, dx, dy);
  const auto b = Fmi::Dynlib::detectTroughAxes(u, v, dx, dy);
  BOOST_CHECK_EQUAL(a.size(), b.size());
  BOOST_CHECK_EQUAL(totalPoints(a), totalPoints(b));
}

// ---------------------------------------------------------------------------
// Blocking indicator
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(blocking_indicator_shape_and_sign)
{
  BOOST_TEST_MESSAGE("+ [blockingIndicator: sign from the row order, too small grids]");

  // Rows from south to north: the height decreases northwards (no block) except for a high
  // centred on row 50 and column 20, which reverses the gradient south of it (a block)
  const int nx = 80;
  const int ny = 80;
  Fmi::Matrix<double> field(nx, ny);
  std::vector<double> lats(ny);
  for (int j = 0; j < ny; ++j)
  {
    lats[j] = 30.0 + 0.5 * j;
    for (int i = 0; i < nx; ++i)
      field(i, j) = 5800.0 - 2.0 * j +
                    2000.0 * std::exp(-(std::pow(j - 50.0, 2) + std::pow(i - 20.0, 2)) / 50.0);
  }
  // The same grid with rows from north to south
  Fmi::Matrix<double> flipped(nx, ny);
  std::vector<double> flipped_lats(lats.rbegin(), lats.rend());
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      flipped(i, j) = field(i, ny - 1 - j);

  // The sign of dy must not matter
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);
  const auto negative_dy = uniform(nx, ny, -50000.0);

  const auto bi = Fmi::Dynlib::blockingIndicator(field, lats, dx, dy);
  BOOST_CHECK_EQUAL(bi.width(), nx);
  BOOST_CHECK_EQUAL(bi.height(), ny);
  BOOST_TEST_MESSAGE("  block " << bi(20, 45) << ", no block " << bi(60, 45));
  BOOST_CHECK(bi(20, 45) > 0.0);  // just south of the high: reversed gradient
  BOOST_CHECK(bi(60, 45) < 0.0);  // far from the high: the normal gradient

  for (const auto* d : {&dy, &negative_dy})
  {
    const auto bf = Fmi::Dynlib::blockingIndicator(flipped, flipped_lats, dx, *d);
    const auto bs = Fmi::Dynlib::blockingIndicator(field, lats, dx, *d);
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
      {
        BOOST_CHECK_CLOSE(bf(i, ny - 1 - j), bi(i, j), 1e-9);
        BOOST_CHECK_CLOSE(bs(i, j), bi(i, j), 1e-9);
      }
  }

  // Too small grids: the index needs 30 rows north and south and a 31 column running mean
  const std::vector<double> short_lats(lats.begin(), lats.begin() + 60);
  std::string error;
  try
  {
    Fmi::Dynlib::blockingIndicator(uniform(nx, 60, 5500.0), short_lats, uniform(nx, 60, 5e4),
                                   uniform(nx, 60, 5e4));
  }
  catch (const std::invalid_argument& e)
  {
    error = e.what();
  }
  BOOST_TEST_MESSAGE("  " << error);
  BOOST_CHECK(error.find("at least 61 rows and 31 columns, got 60 rows") != std::string::npos);
  BOOST_CHECK_THROW(Fmi::Dynlib::blockingIndicator(uniform(30, ny, 5500.0), lats,
                                                   uniform(30, ny, 5e4), uniform(30, ny, 5e4)),
                    std::invalid_argument);
}

// ---------------------------------------------------------------------------
// jetaxis_ff_thres variant
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(jet_axes_ff_thres_below_cutoff_empty)
{
  BOOST_TEST_MESSAGE("+ [detectJetAxesFFThres: all-calm wind -> empty]");
  const int n = 40;
  const auto u = uniform(n, n, 5.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);
  const auto lines = Fmi::Dynlib::detectJetAxesFFThres(u, v, dx, dy);
  BOOST_CHECK(lines.empty());
}

BOOST_AUTO_TEST_CASE(jet_axes_ff_thres_plumbing)
{
  BOOST_TEST_MESSAGE("+ [detectJetAxesFFThres: plumbing + bounds]");
  const int n = 80;
  const auto u = syntheticJetU(n, n, 40.0, 5.0, 60.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  const auto lines = Fmi::Dynlib::detectJetAxesFFThres(u, v, dx, dy);
  BOOST_TEST_MESSAGE("  detected " << lines.size() << " jet axis/axes, "
                                    << totalPoints(lines) << " points total");
  for (const auto& l : lines)
    for (const auto& p : l.points)
    {
      BOOST_CHECK(p.i >= 0.0 && p.i < static_cast<double>(n));
      BOOST_CHECK(p.j >= 0.0 && p.j < static_cast<double>(n));
    }
}

// ---------------------------------------------------------------------------
// RWB gradient reversal
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(rwb_grad_rev_monotone_pv_no_reversal)
{
  BOOST_TEST_MESSAGE("+ [detectRossbyWaveBreakingGradRev: monotone PV, no reversals]");

  const int nx = 40;
  const int ny = 30;
  Fmi::Matrix<double> pv(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      pv(i, j) = 1e-6 * j;

  std::vector<double> lats(ny);
  for (int j = 0; j < ny; ++j)
    lats[j] = 30.0 + j * 0.5;

  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  Fmi::Dynlib::RwbOptions opts;
  opts.ddy_thres = 0.0;
  const auto r = Fmi::Dynlib::detectRossbyWaveBreakingGradRev(pv, lats, dx, dy, opts);

  BOOST_CHECK_EQUAL(r.anticyclonic_flag.width(), nx);
  BOOST_CHECK_EQUAL(r.anticyclonic_flag.height(), ny);

  std::size_t anticyc_flags = 0, cyc_flags = 0;
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      if (r.anticyclonic_flag(i, j) > 0.5) ++anticyc_flags;
      if (r.cyclonic_flag(i, j) > 0.5) ++cyc_flags;
    }
  BOOST_CHECK_EQUAL(anticyc_flags, 0u);
  BOOST_CHECK_EQUAL(cyc_flags, 0u);
}

BOOST_AUTO_TEST_CASE(rwb_grad_rev_reversed_pv_flags_something)
{
  BOOST_TEST_MESSAGE("+ [detectRossbyWaveBreakingGradRev: decreasing PV flags reversals]");

  const int nx = 30;
  const int ny = 30;
  Fmi::Matrix<double> pv(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      pv(i, j) = 1e-6 * (ny - j) + 1e-7 * i;

  std::vector<double> lats(ny);
  for (int j = 0; j < ny; ++j)
    lats[j] = 30.0 + j * 0.5;

  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  Fmi::Dynlib::RwbOptions opts;
  opts.ddy_thres = 0.0;
  const auto r = Fmi::Dynlib::detectRossbyWaveBreakingGradRev(pv, lats, dx, dy, opts);

  std::size_t any_flags = 0;
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      if (r.anticyclonic_flag(i, j) > 0.5 || r.cyclonic_flag(i, j) > 0.5)
        ++any_flags;
  BOOST_TEST_MESSAGE("  reversal flags: " << any_flags);
  BOOST_CHECK(any_flags > 0u);
}

// The gradient is not defined on the first and last row or next to a missing value. Such cells
// are untested like the first and last column: all outputs are zero there, not NaN.
BOOST_AUTO_TEST_CASE(rwb_grad_rev_no_nan_outputs)
{
  BOOST_TEST_MESSAGE("+ [detectRossbyWaveBreakingGradRev: undefined gradients are untested]");

  const int nx = 30;
  const int ny = 30;
  Fmi::Matrix<double> pv(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      pv(i, j) = 1e-6 * (ny - j) + 1e-7 * i;
  pv(10, 15) = std::numeric_limits<double>::quiet_NaN();

  std::vector<double> lats(ny);
  for (int j = 0; j < ny; ++j)
    lats[j] = 30.0 + j * 0.5;

  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  const auto r = Fmi::Dynlib::detectRossbyWaveBreakingGradRev(pv, lats, dx, dy);

  const Fmi::Matrix<double>* fields[] = {&r.anticyclonic_flag,
                                         &r.cyclonic_flag,
                                         &r.anticyclonic_gradmag,
                                         &r.cyclonic_gradmag,
                                         &r.anticyclonic_dfield_dy,
                                         &r.cyclonic_dfield_dy,
                                         &r.tested};
  std::size_t nonfinite = 0;
  for (const auto* f : fields)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        if (!std::isfinite((*f)(i, j)))
          ++nonfinite;
  BOOST_CHECK_EQUAL(nonfinite, 0u);

  // First and last row, and the four neighbours of the missing value
  const int untested[][2] = {{5, 0}, {5, ny - 1}, {9, 15}, {11, 15}, {10, 14}, {10, 16}};
  for (const auto& cell : untested)
  {
    BOOST_CHECK_EQUAL(r.tested(cell[0], cell[1]), 0.0);
    BOOST_CHECK_EQUAL(r.cyclonic_flag(cell[0], cell[1]), 0.0);
    BOOST_CHECK_EQUAL(r.cyclonic_gradmag(cell[0], cell[1]), 0.0);
  }
  // Elsewhere the reversed gradient is tested and flagged as before
  BOOST_CHECK_EQUAL(r.tested(5, 5), 1.0);
  BOOST_CHECK_EQUAL(r.anticyclonic_flag(5, 5) + r.cyclonic_flag(5, 5), 1.0);
}

// The line limit is the number of lines allowed: exactly that many lines must all be returned

BOOST_AUTO_TEST_CASE(fronts_maxgrad_exactly_max_lines)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxGrad: exactly max_lines_per_type lines]");

  const int n = 80;
  const auto field = syntheticFrontField(n, n);
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 1;

  const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts);
  BOOST_REQUIRE(!lines.empty());

  std::size_t counts[3] = {0, 0, 0};
  for (const auto& l : lines)
    ++counts[static_cast<int>(l.type)];
  opts.max_lines_per_type = std::max(counts[0], std::max(counts[1], counts[2]));

  const auto limited = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts);
  BOOST_CHECK_EQUAL(limited.size(), lines.size());
  BOOST_CHECK_EQUAL(totalPoints(limited), totalPoints(lines));
}

// Many separate fragments of the zero line must not end the process: upstream stops when there
// are more than 5 * (number of line slots) connected clusters of points, however short they are

BOOST_AUTO_TEST_CASE(fronts_maxgrad_many_fragments)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxGrad: more point clusters than 5 * max_lines]");

  const int n = 80;
  // The synthetic front and a lattice of small bumps, each of which gives a separate
  // closed zero line of the Laplacian
  auto field = syntheticFrontField(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      for (int b = 0; b < 8; ++b)
        for (int a = 0; a < 8; ++a)
        {
          const double r = std::hypot(i - (5.0 + 10 * a), j - (5.0 + 10 * b));
          field(i, j) += 2.0 * std::exp(-r * r / 4.0);
        }
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 0;
  opts.max_lines_per_type = 1;

  const int code = exitCodeInChild(
      [&]() { Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts); });
  BOOST_REQUIRE_EQUAL(code, 0);

  // and the result has at most max_lines_per_type lines of each type
  const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, opts);
  std::size_t counts[3] = {0, 0, 0};
  for (const auto& l : lines)
    ++counts[static_cast<int>(l.type)];
  BOOST_TEST_MESSAGE("  lines per type: " << counts[0] << " " << counts[1] << " " << counts[2]);
  for (std::size_t count : counts)
    BOOST_CHECK(count <= 1);
}

BOOST_AUTO_TEST_CASE(convergence_lines_exactly_max_lines)
{
  BOOST_TEST_MESSAGE("+ [detectConvergenceLines: exactly max_lines lines]");

  const int n = 60;
  Fmi::Matrix<double> u(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      u(i, j) = (i < n / 2 ? 10.0 : -10.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Dynlib::LineOptions opts;
  opts.smoothing_passes = 2;

  const auto lines = Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts);
  BOOST_REQUIRE(!lines.empty());

  opts.max_lines = lines.size();
  const auto limited = Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts);
  BOOST_CHECK_EQUAL(limited.size(), lines.size());
  BOOST_CHECK_EQUAL(totalPoints(limited), totalPoints(lines));
}

// ---------------------------------------------------------------------------
// Cyclone detection
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(cyclones_synthetic_low)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: single synthetic low]");

  const int nx = 60;
  const int ny = 60;

  Fmi::Matrix<double> msl(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double di = i - nx / 2.0;
      const double dj = j - ny / 2.0;
      msl(i, j) = 101325.0 - 1500.0 * std::exp(-(di * di + dj * dj) / (2.0 * 100.0));
    }

  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < ny; ++j)
    lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::CycloneOptions opts;
  opts.max_cyclones = 50;
  opts.min_size_km2 = 100.0;
  opts.min_prominence = 100.0;
  const auto r =
      Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);

  BOOST_TEST_MESSAGE("  detected " << r.cyclones.size() << " cyclone(s)");
  BOOST_CHECK_EQUAL(r.mask.width(), nx);
  BOOST_CHECK_EQUAL(r.mask.height(), ny);
  BOOST_REQUIRE(!r.cyclones.empty());
  BOOST_CHECK_CLOSE(r.cyclones[0].longitude, lons[nx / 2], 5.0);
  BOOST_CHECK_CLOSE(r.cyclones[0].latitude, lats[ny / 2], 5.0);
}

// On a regional grid the first and last columns are not neighbours: lows near the west and east
// edges must not end each other across the edges. With cyclic_ew they are neighbours.

BOOST_AUTO_TEST_CASE(cyclones_near_edges_of_regional_grid)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: lows near the west and east edges]");

  const int nx = 60;
  const int ny = 60;
  Fmi::Matrix<double> msl(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double dj = j - 30.0;
      const double dw = i - 4.0;
      const double de = i - 50.0;
      msl(i, j) = 101325.0 - 1500.0 * std::exp(-(dw * dw + dj * dj) / 50.0) -
                  1200.0 * std::exp(-(de * de + dj * dj) / 50.0);
    }
  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);
  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < ny; ++j)
    lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::CycloneOptions opts;
  opts.min_size_km2 = 100.0;
  opts.min_prominence = 100.0;
  const auto r = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);
  BOOST_REQUIRE_EQUAL(r.cyclones.size(), 2U);
  BOOST_TEST_MESSAGE("  sizes " << r.cyclones[0].size_km2 << " " << r.cyclones[1].size_km2);
  // Each low extends to its own edge and to the middle of the grid, where they meet
  const auto west = r.mask(4, 30);
  const auto east = r.mask(50, 30);
  BOOST_REQUIRE(west != 0 && east != 0 && west != east);
  for (int i = 0; i < nx; ++i)
    if (i < 24)
      BOOST_CHECK_EQUAL(r.mask(i, 30), west);
    else if (i > 30)
      BOOST_CHECK_EQUAL(r.mask(i, 30), east);

  // With cyclic_ew they meet also across the seam and stay smaller
  opts.cyclic_ew = true;
  const auto rc = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);
  BOOST_REQUIRE_EQUAL(rc.cyclones.size(), 2U);
  BOOST_TEST_MESSAGE("  cyclic sizes " << rc.cyclones[0].size_km2 << " "
                                       << rc.cyclones[1].size_km2);
  BOOST_CHECK(rc.cyclones[0].size_km2 + rc.cyclones[1].size_km2 <
              r.cyclones[0].size_km2 + r.cyclones[1].size_km2);
}

// A minimum shared by two or four cells (the centre of the low between grid points, as with
// pressures rounded in packing) is a cyclone like a minimum in one cell

BOOST_AUTO_TEST_CASE(cyclones_minimum_shared_by_cells)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: minimum shared by several cells]");

  const int nx = 60;
  const int ny = 60;
  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < ny; ++j)
    lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::CycloneOptions opts;
  opts.max_cyclones = 50;
  opts.min_size_km2 = 100.0;
  opts.min_prominence = 100.0;

  // The centre half a cell off in x, and in both x and y
  const double offsets[][2] = {{0.5, 0.0}, {0.5, 0.5}};
  for (const auto& offset : offsets)
  {
    Fmi::Matrix<double> msl(nx, ny);
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
      {
        const double di = i - nx / 2.0 + offset[0];
        const double dj = j - ny / 2.0 + offset[1];
        msl(i, j) = 101325.0 - 1500.0 * std::exp(-(di * di + dj * dj) / (2.0 * 100.0));
      }
    BOOST_REQUIRE_EQUAL(msl(nx / 2 - 1, ny / 2), msl(nx / 2, ny / 2));

    const auto r = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);
    BOOST_REQUIRE_EQUAL(r.cyclones.size(), 1u);
    BOOST_CHECK_SMALL(r.cyclones[0].longitude - lons[nx / 2], 0.51);
    BOOST_CHECK_SMALL(r.cyclones[0].latitude - lats[ny / 2], 0.51);
    BOOST_CHECK_CLOSE(r.cyclones[0].min_value, msl(nx / 2, ny / 2), 1e-9);
    // The cyclone covers the grid as the low centred on a grid point does
    BOOST_CHECK_CLOSE(r.cyclones[0].size_km2, nx * ny * 625.0, 1e-6);
    BOOST_CHECK_EQUAL(r.mask(nx / 2 - 1, ny / 2), 1.0);
    BOOST_CHECK_EQUAL(r.mask(nx / 2, ny / 2), 1.0);
    BOOST_CHECK_EQUAL(r.mask(5, 5), 1.0);
  }
}

// Missing values (NaN) must not disturb the order in which the valid cells are processed

BOOST_AUTO_TEST_CASE(cyclones_synthetic_low_with_missing_values)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: synthetic low and missing values]");

  const int nx = 60;
  const int ny = 60;

  Fmi::Matrix<double> msl(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double di = i - nx / 2.0;
      const double dj = j - ny / 2.0;
      msl(i, j) = 101325.0 - 1500.0 * std::exp(-(di * di + dj * dj) / (2.0 * 100.0));
    }

  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < ny; ++j)
    lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::CycloneOptions opts;
  opts.max_cyclones = 50;
  opts.min_size_km2 = 100.0;
  opts.min_prominence = 100.0;
  const auto expected = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);
  BOOST_REQUIRE_EQUAL(expected.cyclones.size(), 1u);

  // Missing values in the two leftmost columns, far away from the low
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < 2; ++i)
      if ((i + j) % 2 == 0)
        msl(i, j) = std::numeric_limits<double>::quiet_NaN();

  const auto r = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);

  BOOST_TEST_MESSAGE("  detected " << r.cyclones.size() << " cyclone(s)");
  BOOST_REQUIRE_EQUAL(r.cyclones.size(), 1u);
  BOOST_CHECK_EQUAL(r.cyclones[0].longitude, expected.cyclones[0].longitude);
  BOOST_CHECK_EQUAL(r.cyclones[0].latitude, expected.cyclones[0].latitude);
  BOOST_CHECK_EQUAL(r.cyclones[0].min_value, expected.cyclones[0].min_value);
  BOOST_CHECK_EQUAL(r.cyclones[0].size_km2, expected.cyclones[0].size_km2);
}

BOOST_AUTO_TEST_CASE(cyclones_flat_field_empty)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: flat field -> no cyclones]");
  const int nx = 30, ny = 30;
  const auto msl = uniform(nx, ny, 101325.0);
  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);
  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i) lons[i] = i * 0.5;
  for (int j = 0; j < ny; ++j) lats[j] = 40.0 + j * 0.5;

  const auto r = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy);
  BOOST_CHECK(r.cyclones.empty());
}

// A rejected candidate (here a shallow dimple on the flank of a deep low) must not hide the
// cyclones found after it, and the mask values must index the returned cyclones

BOOST_AUTO_TEST_CASE(cyclones_after_rejected_candidate)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: valid cyclone after a rejected candidate]");

  const int nx = 80;
  const int ny = 80;

  // Candidates in order of depth: a deep low, a dimple on its flank, a separate shallow low
  Fmi::Matrix<double> msl(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double r1 = std::hypot(i - 25.0, j - 25.0);
      const double r2 = std::hypot(i - 45.0, j - 25.0);
      const double r3 = std::hypot(i - 60.0, j - 60.0);
      msl(i, j) = 101325.0 - 3000.0 * std::exp(-r1 * r1 / 128.0) -
                  250.0 * std::exp(-r2 * r2 / 4.5) - 300.0 * std::exp(-r3 * r3 / 32.0);
    }

  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < ny; ++j)
    lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::CycloneOptions opts;
  opts.max_cyclones = 50;
  opts.min_size_km2 = 100.0;
  opts.min_distance_km = 100.0;
  opts.min_prominence = 200.0;
  const auto r = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);

  BOOST_TEST_MESSAGE("  detected " << r.cyclones.size() << " cyclone(s)");
  for (const auto& c : r.cyclones)
    BOOST_TEST_MESSAGE("  lon " << c.longitude << " lat " << c.latitude << " min " << c.min_value
                                << " outer " << c.outer_value << " size " << c.size_km2);
  BOOST_REQUIRE_EQUAL(r.cyclones.size(), 2u);
  BOOST_CHECK_EQUAL(r.cyclones[0].longitude, lons[25]);
  BOOST_CHECK_EQUAL(r.cyclones[0].latitude, lats[25]);
  BOOST_CHECK_EQUAL(r.cyclones[1].longitude, lons[60]);
  BOOST_CHECK_EQUAL(r.cyclones[1].latitude, lats[60]);

  // cell value k marks the (k-1)-th cyclone
  BOOST_CHECK_EQUAL(r.mask(25, 25), 1.0);
  BOOST_CHECK_EQUAL(r.mask(60, 60), 2.0);
  double maxmask = 0.0;
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      maxmask = std::max(maxmask, r.mask(i, j));
  BOOST_CHECK_EQUAL(maxmask, 2.0);
}

// More candidates than max_cyclones: the deepest ones are returned and nothing is written
// past the result arrays (the overflow itself is seen with valgrind)

BOOST_AUTO_TEST_CASE(cyclones_more_than_max_cyclones)
{
  BOOST_TEST_MESSAGE("+ [detectCyclonesByContour: more lows than max_cyclones]");

  const int nx = 60;
  const int ny = 60;

  // 7 x 7 lows 8 cells apart, each deeper than the previous one
  Fmi::Matrix<double> msl(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      double value = 101325.0;
      for (int b = 0; b < 7; ++b)
        for (int a = 0; a < 7; ++a)
        {
          const double r = std::hypot(i - (6.0 + 8 * a), j - (6.0 + 8 * b));
          value -= (500.0 + 10.0 * (a + 7 * b)) * std::exp(-r * r / 8.0);
        }
      msl(i, j) = value;
    }

  const auto oro = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < ny; ++j)
    lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::CycloneOptions opts;
  opts.max_cyclones = 5;
  opts.min_size_km2 = 100.0;
  opts.min_distance_km = 100.0;
  opts.min_prominence = 100.0;
  const auto r = Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy, opts);

  BOOST_TEST_MESSAGE("  detected " << r.cyclones.size() << " cyclone(s)");
  BOOST_REQUIRE_EQUAL(r.cyclones.size(), 5u);
  // The five deepest lows are the last five of the top row
  for (std::size_t k = 0; k < 5; ++k)
  {
    BOOST_CHECK_EQUAL(r.cyclones[k].longitude, lons[6 + 8 * (6 - k)]);
    BOOST_CHECK_EQUAL(r.cyclones[k].latitude, lats[6 + 8 * 6]);
    BOOST_CHECK_EQUAL(r.mask(6 + 8 * (6 - k), 6 + 8 * 6), k + 1.0);
  }
  double maxmask = 0.0;
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      maxmask = std::max(maxmask, r.mask(i, j));
  BOOST_CHECK_EQUAL(maxmask, 5.0);
}

// ---------------------------------------------------------------------------
// Precipitation blob detection
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(blobs_two_peaks)
{
  BOOST_TEST_MESSAGE("+ [detectPrecipitationBlobs: two synthetic peaks]");

  const int nx = 60, ny = 60;
  Fmi::Matrix<double> precip(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double d1 = std::hypot(i - 20.0, j - 20.0);
      const double d2 = std::hypot(i - 40.0, j - 40.0);
      precip(i, j) = 20.0 * std::exp(-d1 * d1 / 8.0) + 15.0 * std::exp(-d2 * d2 / 8.0);
    }

  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i) lons[i] = i * 0.5;
  for (int j = 0; j < ny; ++j) lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::BlobOptions opts;
  opts.max_blobs = 20;
  opts.min_distance_km = 50.0;

  const auto r =
      Fmi::Dynlib::detectPrecipitationBlobs(precip, lons, lats, dx, dy, opts);

  BOOST_TEST_MESSAGE("  detected " << r.blobs.size() << " blob(s)");
  BOOST_CHECK_EQUAL(r.mask.width(), nx);
  BOOST_CHECK_EQUAL(r.mask.height(), ny);
  BOOST_CHECK(r.blobs.size() >= 1u);
}

// More blobs than max_blobs: the strongest ones are returned and nothing is written past the
// result arrays (the overflow itself is seen with valgrind)

BOOST_AUTO_TEST_CASE(blobs_more_than_max_blobs)
{
  BOOST_TEST_MESSAGE("+ [detectPrecipitationBlobs: more peaks than max_blobs]");

  const int nx = 60, ny = 60;
  Fmi::Matrix<double> precip(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      double value = 0.0;
      for (int b = 0; b < 7; ++b)
        for (int a = 0; a < 7; ++a)
        {
          const double r = std::hypot(i - (6.0 + 8 * a), j - (6.0 + 8 * b));
          value += (10.0 + 0.1 * (a + 7 * b)) * std::exp(-r * r / 2.0);
        }
      // exact zeros between the peaks keep the blobs apart
      precip(i, j) = (value < 0.01 ? 0.0 : value);
    }

  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  std::vector<double> lons(nx), lats(ny);
  for (int i = 0; i < nx; ++i) lons[i] = i * 0.5;
  for (int j = 0; j < ny; ++j) lats[j] = 40.0 + j * 0.5;

  Fmi::Dynlib::BlobOptions opts;
  opts.max_blobs = 2;
  opts.min_distance_km = 50.0;

  const auto r = Fmi::Dynlib::detectPrecipitationBlobs(precip, lons, lats, dx, dy, opts);

  BOOST_TEST_MESSAGE("  detected " << r.blobs.size() << " blob(s)");
  BOOST_REQUIRE_EQUAL(r.blobs.size(), 2u);
  for (std::size_t k = 0; k < 2; ++k)
  {
    BOOST_CHECK_EQUAL(r.blobs[k].longitude, lons[6 + 8 * (6 - k)]);
    BOOST_CHECK_EQUAL(r.blobs[k].latitude, lats[6 + 8 * 6]);
    BOOST_CHECK_EQUAL(r.mask(6 + 8 * (6 - k), 6 + 8 * 6), k + 1.0);
  }
  double maxmask = 0.0;
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      maxmask = std::max(maxmask, r.mask(i, j));
  BOOST_CHECK_EQUAL(maxmask, 2.0);
}

// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(latlon_grid_spacing_shape_and_positivity)
{
  Fmi::Matrix<double> dx, dy;
  Fmi::Dynlib::latLonDoubleGridSpacing(20, 10, 30.0, 0.5, dx, dy);
  BOOST_CHECK_EQUAL(dx.width(), 20);
  BOOST_CHECK_EQUAL(dx.height(), 10);
  BOOST_CHECK(dx(0, 0) > 0.0);
  BOOST_CHECK(dy(0, 0) > 0.0);
  // dx should shrink at higher latitudes (larger j in this setup).
  BOOST_CHECK(dx(0, 0) > dx(0, 9));
}

// ---------------------------------------------------------------------------
// Standard output
// ---------------------------------------------------------------------------

namespace
{
// Run a function in a child process with its standard output going to a pipe, and return what
// it wrote. The child ends with exit() so that the Fortran runtime flushes its buffered units.
template <typename Function>
std::string stdoutInChild(Function&& function)
{
  fflush(nullptr);
  int fds[2];
  if (pipe(fds) != 0)
    return "pipe failed";
  const pid_t pid = fork();
  if (pid < 0)
    return "fork failed";
  if (pid == 0)
  {
    close(fds[0]);
    dup2(fds[1], STDOUT_FILENO);
    close(fds[1]);
    alarm(120);  // never hang the suite
    try
    {
      function();
    }
    catch (...)
    {
    }
    fflush(nullptr);
    exit(0);
  }
  close(fds[1]);
  std::string output;
  char buffer[4096];
  ssize_t n;
  while ((n = read(fds[0], buffer, sizeof(buffer))) > 0)
    output.append(buffer, n);
  close(fds[0]);
  int status = 0;
  waitpid(pid, &status, 0);
  return output;
}
}  // namespace

// The upstream detectors printed 'preparing' and a "k of nz" progress line ending in a carriage
// return on every call: the output of a program writing its product to stdout got them mixed in

BOOST_AUTO_TEST_CASE(detectors_write_nothing_to_stdout)
{
  BOOST_TEST_MESSAGE("+ [all detectors: nothing is written to standard output]");

  const int n = 60;
  const auto field = syntheticFrontField(n, n);
  const auto jet = syntheticJetU(n, n, 30.0, 5.0, 60.0);
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  Fmi::Matrix<double> msl(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
    {
      const double r2 = std::pow(i - n / 2.0, 2) + std::pow(j - n / 2.0, 2);
      msl(i, j) = 101325.0 - 1500.0 * std::exp(-r2 / 200.0);
    }
  const auto oro = uniform(n, n, 0.0);
  std::vector<double> lons(n), lats(n);
  for (int i = 0; i < n; ++i)
    lons[i] = -10.0 + i * 0.5;
  for (int j = 0; j < n; ++j)
    lats[j] = 40.0 + j * 0.5;

  const std::string output = stdoutInChild(
      [&]()
      {
        Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy);
        Fmi::Dynlib::detectFrontsMaxCurv(field, u, v, dx, dy);
        Fmi::Dynlib::detectJetAxes(jet, v, dx, dy);
        Fmi::Dynlib::detectJetAxesFFThres(jet, v, dx, dy);
        Fmi::Dynlib::detectConvergenceLines(jet, v, dx, dy);
        Fmi::Dynlib::detectDeformationLines(jet, v, dx, dy);
        Fmi::Dynlib::detectVorticityLines(jet, v, dx, dy);
        Fmi::Dynlib::detectRossbyWaveBreakingGradRev(field, lats, dx, dy);
        Fmi::Dynlib::detectCyclonesByContour(msl, oro, lons, lats, dx, dy);
        Fmi::Dynlib::detectPrecipitationBlobs(field, lons, lats, dx, dy);
        try
        {
          Fmi::Dynlib::blockingIndicator(field, lats, dx, dy);  // 60 rows: too small, no output
        }
        catch (const std::invalid_argument&)
        {
        }
      });
  BOOST_CHECK_MESSAGE(output.empty(), "standard output: '" << output << "'");
}

BOOST_AUTO_TEST_CASE(latlon_grid_spacing_north_to_south)
{
  BOOST_TEST_MESSAGE("+ [latLonDoubleGridSpacing: rows from north to south]");
  Fmi::Matrix<double> dx, dy;
  Fmi::Dynlib::latLonDoubleGridSpacing(20, 10, 60.0, -0.5, dx, dy);
  // Columns still run from west to east: the zonal spacing must not take the sign of dlat
  BOOST_CHECK(dx(0, 0) > 0.0);
  BOOST_CHECK(dx(19, 9) > 0.0);
  // Latitude decreases with the row index
  BOOST_CHECK(dy(0, 0) < 0.0);
  // Rows nearer to the equator are wider
  BOOST_CHECK(dx(0, 9) > dx(0, 0));
}

// ---------------------------------------------------------------------------
// Global grids (cyclic east-west)
// ---------------------------------------------------------------------------

namespace
{
// A zonal front around the whole globe on a 1 degree grid, rows from 20N to 70N. The front
// wanders in latitude so that it crosses the seam between the last and the first column at
// an angle.
struct GlobalFront
{
  static constexpr int nx = 360;
  static constexpr int ny = 51;
  Fmi::Matrix<double> field{nx, ny};
  Fmi::Matrix<double> u{nx, ny};
  Fmi::Matrix<double> v{nx, ny};
  Fmi::Matrix<double> dx;
  Fmi::Matrix<double> dy;

  GlobalFront()
  {
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
      {
        const double lat = 20.0 + j;
        const double lat0 = 45.0 + 5.0 * std::sin(2 * M_PI * (i + 20) / nx);
        field(i, j) = 280.0 - 5.0 * std::tanh((lat - lat0) / 3.0);
        u(i, j) = 15.0;
        v(i, j) = 0.0;
      }
    Fmi::Dynlib::latLonDoubleGridSpacing(nx, ny, 20.0, 1.0, dx, dy);
  }
};

// Does a single line have points in both edge columns (it crosses the seam)?
bool lineCrossesSeam(const std::vector<Fmi::Dynlib::FrontLine>& lines, int nx)
{
  for (const auto& l : lines)
  {
    bool west = false, east = false;
    for (const auto& p : l.points)
    {
      west = west || (p.i < 1.0);
      east = east || (p.i > nx - 2.0);
    }
    if (west && east)
      return true;
  }
  return false;
}

std::size_t edgePoints(const std::vector<Fmi::Dynlib::FrontLine>& lines, int nx, bool finite)
{
  std::size_t n = 0;
  for (const auto& l : lines)
    for (const auto& p : l.points)
      if ((p.i < 1.0 || p.i > nx - 2.0) && (!finite || std::isfinite(p.value)))
        ++n;
  return n;
}
}  // namespace

BOOST_AUTO_TEST_CASE(global_grid_is_cyclic)
{
  BOOST_CHECK(Fmi::Dynlib::isCyclicEastWest(360, 1.0));
  BOOST_CHECK(Fmi::Dynlib::isCyclicEastWest(1440, 0.25));
  BOOST_CHECK(Fmi::Dynlib::isCyclicEastWest(3600, static_cast<float>(0.1)));
  BOOST_CHECK(!Fmi::Dynlib::isCyclicEastWest(361, 1.0));
  BOOST_CHECK(!Fmi::Dynlib::isCyclicEastWest(100, 1.0));
}

// Without the cyclic flag the derivatives are NaN in the first and last columns and the front
// ends before the seam; with it the front continues across the seam

BOOST_AUTO_TEST_CASE(fronts_maxgrad_across_the_seam)
{
  BOOST_TEST_MESSAGE("+ [detectFrontsMaxGrad: global grid, front crossing the seam]");
  const GlobalFront g;
  Fmi::Dynlib::FrontOptions opts;
  opts.smoothing_passes = 1;

  const auto cut = Fmi::Dynlib::detectFrontsMaxGrad(g.field, g.u, g.v, g.dx, g.dy, opts);
  BOOST_TEST_MESSAGE("  not cyclic: " << cut.size() << " lines, " << totalPoints(cut)
                                      << " points, " << edgePoints(cut, g.nx, false)
                                      << " in the edge columns");
  BOOST_REQUIRE(!cut.empty());
  BOOST_CHECK(!lineCrossesSeam(cut, g.nx));
  BOOST_CHECK_EQUAL(edgePoints(cut, g.nx, false), 0U);

  opts.cyclic_ew = true;
  const auto lines = Fmi::Dynlib::detectFrontsMaxGrad(g.field, g.u, g.v, g.dx, g.dy, opts);
  BOOST_TEST_MESSAGE("  cyclic: " << lines.size() << " lines, " << totalPoints(lines)
                                  << " points, " << edgePoints(lines, g.nx, true)
                                  << " finite in the edge columns");
  BOOST_CHECK(lineCrossesSeam(lines, g.nx));
  BOOST_CHECK(edgePoints(lines, g.nx, true) > 0U);
  BOOST_CHECK_EQUAL(edgePoints(lines, g.nx, true), edgePoints(lines, g.nx, false));

  // The flag is reset after the call
  const auto again = Fmi::Dynlib::detectFrontsMaxGrad(g.field, g.u, g.v, g.dx, g.dy, {});
  BOOST_CHECK(!lineCrossesSeam(again, g.nx));
}

// Rossby wave breaking: the edge columns are tested only on a cyclic grid

BOOST_AUTO_TEST_CASE(rwb_grad_rev_edge_columns_on_global_grid)
{
  BOOST_TEST_MESSAGE("+ [detectRossbyWaveBreakingGradRev: global grid edge columns]");
  const GlobalFront g;
  std::vector<double> lats(g.ny);
  for (int j = 0; j < g.ny; ++j)
    lats[j] = 20.0 + j;

  Fmi::Dynlib::RwbOptions opts;
  const auto cut = Fmi::Dynlib::detectRossbyWaveBreakingGradRev(g.field, lats, g.dx, g.dy, opts);
  opts.cyclic_ew = true;
  const auto all = Fmi::Dynlib::detectRossbyWaveBreakingGradRev(g.field, lats, g.dx, g.dy, opts);

  double cut_edges = 0, all_edges = 0;
  for (int j = 1; j < g.ny - 1; ++j)
  {
    cut_edges += cut.tested(0, j) + cut.tested(g.nx - 1, j);
    all_edges += all.tested(0, j) + all.tested(g.nx - 1, j);
    BOOST_CHECK(std::isfinite(all.anticyclonic_dfield_dy(0, j)));
    BOOST_CHECK(std::isfinite(all.cyclonic_dfield_dy(g.nx - 1, j)));
  }
  BOOST_TEST_MESSAGE("  tested edge cells: not cyclic " << cut_edges << ", cyclic " << all_edges);
  BOOST_CHECK_EQUAL(cut_edges, 0.0);
  BOOST_CHECK_EQUAL(all_edges, 2.0 * (g.ny - 2));
}

// ---------------------------------------------------------------------------
// Limit of candidate points joined into lines
// ---------------------------------------------------------------------------

namespace
{
// The message of the std::runtime_error thrown by function, empty if none
template <typename Function>
std::string runtimeError(Function&& function)
{
  try
  {
    function();
  }
  catch (const std::runtime_error& e)
  {
    return e.what();
  }
  return "";
}
}  // namespace

// Upstream joins all candidate points with n x n work arrays (28 * n^2 bytes) and a recursion
// n deep: more points than max_candidate_points must throw instead

BOOST_AUTO_TEST_CASE(line_detection_candidate_point_limit)
{
  BOOST_TEST_MESSAGE("+ [line detectors: more candidate points than max_candidate_points]");

  const int n = 80;
  const auto field = syntheticFrontField(n, n);
  const auto u = uniform(n, n, 15.0);
  const auto v = uniform(n, n, 0.0);
  const auto dx = regularGridSpacing(n, n);
  const auto dy = regularGridSpacing(n, n);

  // Fronts (zero points, line_locate)
  Fmi::Dynlib::FrontOptions fopts;
  fopts.smoothing_passes = 1;
  BOOST_REQUIRE(totalPoints(Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, fopts)) > 10U);
  fopts.max_candidate_points = 10;
  std::string error =
      runtimeError([&]() { Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, fopts); });
  BOOST_TEST_MESSAGE("  fronts: " << error);
  BOOST_CHECK(error.rfind("Too many candidate points for line detection: ", 0) == 0);
  BOOST_CHECK(error.size() > 4 && error.substr(error.size() - 5) == " > 10");
  error = runtimeError([&]() { Fmi::Dynlib::detectFrontsMaxCurv(field, u, v, dx, dy, fopts); });
  BOOST_CHECK(error.rfind("Too many candidate points for line detection: ", 0) == 0);

  // Convergence lines (maximum points, maxline_locate)
  Fmi::Matrix<double> uc(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      uc(i, j) = (i < n / 2 ? 10.0 : -10.0);
  Fmi::Dynlib::LineOptions lopts;
  lopts.smoothing_passes = 2;
  const auto lines = Fmi::Dynlib::detectConvergenceLines(uc, v, dx, dy, lopts);
  BOOST_TEST_MESSAGE("  convergence lines without a limit: " << totalPoints(lines) << " points");
  lopts.max_candidate_points = 5;
  error = runtimeError([&]() { Fmi::Dynlib::detectConvergenceLines(uc, v, dx, dy, lopts); });
  BOOST_TEST_MESSAGE("  convergence lines: " << error);
  BOOST_CHECK(error.rfind("Too many candidate points for line detection: ", 0) == 0);

  // The limit is reset after the call
  lopts.max_candidate_points = Fmi::Dynlib::LineOptions().max_candidate_points;
  BOOST_CHECK_EQUAL(totalPoints(Fmi::Dynlib::detectConvergenceLines(uc, v, dx, dy, lopts)),
                    totalPoints(lines));
  fopts.max_candidate_points = 0;
  BOOST_CHECK(totalPoints(Fmi::Dynlib::detectFrontsMaxGrad(field, u, v, dx, dy, fopts)) > 10U);
}

// More lines than max_lines or more points than max_points must throw: upstream wrote the end of
// the last line past the offset array at max_lines + 1 lines and ended the process with `stop 1`
// at max_lines + 2 lines or more points than max_points

BOOST_AUTO_TEST_CASE(line_detection_output_limits)
{
  BOOST_TEST_MESSAGE("+ [line detectors: more lines or points than the output arrays allow]");

  // Three convergence lines, at columns 20, 60 and 100
  const int nx = 120;
  const int ny = 60;
  Fmi::Matrix<double> u(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      u(i, j) = ((i / 20) % 2 == 0 ? 10.0 : -10.0);
  const auto v = uniform(nx, ny, 0.0);
  const auto dx = regularGridSpacing(nx, ny);
  const auto dy = regularGridSpacing(nx, ny);

  Fmi::Dynlib::LineOptions opts;
  opts.smoothing_passes = 2;
  const auto lines = Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts);
  BOOST_TEST_MESSAGE("  " << lines.size() << " lines, " << totalPoints(lines) << " points");
  BOOST_REQUIRE(lines.size() >= 3U);

  for (std::size_t max_lines : {lines.size() - 1, lines.size() - 2})
  {
    opts.max_lines = max_lines;
    BOOST_REQUIRE_EQUAL(
        exitCodeInChild([&]() { Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts); }), 2);
    const std::string error =
        runtimeError([&]() { Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts); });
    BOOST_TEST_MESSAGE("  max_lines " << max_lines << ": " << error);
    BOOST_CHECK_EQUAL(error,
                      "Too many lines for line detection: more than max_lines = " +
                          std::to_string(max_lines));
  }

  opts.max_lines = Fmi::Dynlib::LineOptions().max_lines;
  opts.max_points = totalPoints(lines) - 1;
  BOOST_REQUIRE_EQUAL(
      exitCodeInChild([&]() { Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts); }), 2);
  const std::string error =
      runtimeError([&]() { Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts); });
  BOOST_TEST_MESSAGE("  max_points " << opts.max_points << ": " << error);
  BOOST_CHECK_EQUAL(error,
                    "Too many line points for line detection: more than max_points = " +
                        std::to_string(opts.max_points));

  // Within the limits the lines are returned
  opts.max_points = totalPoints(lines);
  opts.max_lines = lines.size();
  BOOST_CHECK_EQUAL(totalPoints(Fmi::Dynlib::detectConvergenceLines(u, v, dx, dy, opts)),
                    totalPoints(lines));
}
