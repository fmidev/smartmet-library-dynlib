#include "Dynlib.h"
#include "DynlibC.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>

namespace Fmi
{
namespace Dynlib
{

namespace
{
constexpr double kEarthRadius = 6371000.0;
constexpr double kPi = 3.14159265358979323846;

// The Fortran detectors keep their thresholds and smoothing settings in
// module-level variables that every call resets and overrides, and the
// upstream code is not thread safe in general. All calls into Fortran are
// therefore serialized.
std::mutex& fortran_mutex()
{
  static std::mutex mutex;
  return mutex;
}

// Sets the upstream grid_cyclic_ew flag for one detection and resets it afterwards, so that
// a periodic grid does not leak into the next call. Construct it while holding fortran_mutex.
class CyclicEastWest
{
 public:
  explicit CyclicEastWest(bool cyclic) { dynlib_set_grid_cyclic_ew(cyclic ? 1 : 0); }
  ~CyclicEastWest() { dynlib_set_grid_cyclic_ew(0); }
  CyclicEastWest(const CyclicEastWest&) = delete;
  CyclicEastWest& operator=(const CyclicEastWest&) = delete;
};

// Sets the limit of candidate points joined into lines for one detection and resets it
// afterwards. Construct it while holding fortran_mutex, and call check() after the detection.
class LinePointLimit
{
 public:
  // max_points and max_lines are the caller's output limits, used in the error messages
  LinePointLimit(std::size_t limit, std::size_t max_points, std::size_t max_lines)
      : itsLimit(limit), itsMaxPoints(max_points), itsMaxLines(max_lines)
  {
    dynlib_set_line_point_limit(static_cast<int32_t>(
        std::min(limit, static_cast<std::size_t>(std::numeric_limits<int32_t>::max()))));
  }
  ~LinePointLimit() { dynlib_set_line_point_limit(0); }
  LinePointLimit(const LinePointLimit&) = delete;
  LinePointLimit& operator=(const LinePointLimit&) = delete;

  void check() const
  {
    const int32_t count = dynlib_line_points_over();
    if (count > 0)
      throw std::runtime_error("Too many candidate points for line detection: " +
                               std::to_string(count) + " > " + std::to_string(itsLimit));
    const int32_t overflow = dynlib_line_output_overflow();
    if (overflow == 1)
      throw std::runtime_error("Too many line points for line detection: more than max_points = " +
                               std::to_string(itsMaxPoints));
    if (overflow != 0)
      throw std::runtime_error("Too many lines for line detection: more than max_lines = " +
                               std::to_string(itsMaxLines));
  }

 private:
  std::size_t itsLimit;
  std::size_t itsMaxPoints;
  std::size_t itsMaxLines;
};

// The size of the point work array of upstream line_locate (nn in detect_lines.f90)
constexpr std::size_t kUpstreamMaxLinePoints = 30000;

// The number of line offset slots passed to the detectors that use upstream line_locate
// (fronts and jet axes). Upstream ends the process with `stop 1` when the points form more
// than five times this many connected clusters, whether or not they are long enough to be
// lines, and when there are more lines than slots. There cannot be more clusters or lines
// than points, so with this many slots neither happens; the lines over the caller's limit
// are dropped when decoding. The extra slot is for the end of the last line.
int32_t lineOffsetSlots(std::size_t max_lines)
{
  return static_cast<int32_t>(std::max(max_lines, kUpstreamMaxLinePoints)) + 1;
}

void checkSameShape(const Fmi::Matrix<double>& a,
                    const Fmi::Matrix<double>& b,
                    const char* name)
{
  if (a.width() != b.width() || a.height() != b.height())
    throw std::invalid_argument(std::string("Dynlib: shape mismatch for ") + name);
}

// Decode a single list of (column, row, value) points into a vector of
// LineFeature. The offsets in off_t are scanned as a monotonically
// non-decreasing sequence in [0, no]; the loop stops at the first
// NaN, out-of-range value, or non-monotone step. At most max_lines
// lines are returned.
std::vector<LineFeature> decodeLines(const double* off_t,
                                     const double* pts_t,
                                     int32_t nf,
                                     int32_t no,
                                     std::size_t max_lines)
{
  // Upstream line_locate declares the offset buffer as intent(out),
  // which allows the compiler to clobber any pre-call NaN fill — in
  // practice uninitialised slots contain stack garbage (often
  // subnormal doubles). We therefore accept only values that are
  // actual non-negative integers in range. The sentinel at the end
  // of the valid prefix equals the total point count, so a value
  // that exceeds `no` is also treated as out-of-range garbage.
  std::vector<int32_t> offsets;
  offsets.reserve(16);
  double prev = -1.0;
  for (int32_t f = 0; f < nf; ++f)
  {
    const double v = off_t[f];
    if (!std::isfinite(v))
      break;
    if (v < 0.0 || v > static_cast<double>(no))
      break;
    if (v != std::floor(v))   // garbage subnormals fail this check
      break;
    if (v < prev)             // offsets must be non-decreasing
      break;
    offsets.push_back(static_cast<int32_t>(v));
    prev = v;
  }

  std::vector<LineFeature> out;
  for (std::size_t k = 0; k + 1 < offsets.size() && out.size() < max_lines; ++k)
  {
    const int32_t start = offsets[k];
    const int32_t end = offsets[k + 1];
    if (end <= start)
      continue;

    LineFeature line;
    line.points.reserve(static_cast<std::size_t>(end - start));
    for (int32_t p = start; p < end; ++p)
    {
      // Upstream stores the x index (column) first and the y index (row) second, both as
      // 1-based Fortran indices. FeaturePoint has 0-based indices.
      const double i = pts_t[p * 3 + 0];
      const double j = pts_t[p * 3 + 1];
      const double val = pts_t[p * 3 + 2];
      if (std::isnan(j) || std::isnan(i))
        break;
      line.points.push_back({j - 1.0, i - 1.0, val});
    }
    if (!line.points.empty())
      out.push_back(std::move(line));
  }
  return out;
}

// Three-type variant used for fronts. t = 0 cold, 1 warm, 2 stationary.
std::vector<FrontLine> decodeTypedFronts(const double* off,
                                         const double* pts,
                                         int32_t nf,
                                         int32_t no,
                                         std::size_t max_lines)
{
  std::vector<FrontLine> out;
  for (int32_t t = 0; t < 3; ++t)
  {
    const double* off_t = &off[static_cast<std::size_t>(t) * nf];
    const double* pts_t = &pts[static_cast<std::size_t>(t) * no * 3];
    auto lines = decodeLines(off_t, pts_t, nf, no, max_lines);
    for (auto& l : lines)
    {
      FrontLine fl;
      fl.type = static_cast<FrontType>(t);
      fl.points = std::move(l.points);
      out.push_back(std::move(fl));
    }
  }
  return out;
}

// Validate input shapes against the reference field and return (nx, ny)
// as int32_t. Throws if grid is too small.
std::pair<int32_t, int32_t> checkAndGetDims(const Fmi::Matrix<double>& ref,
                                            const Fmi::Matrix<double>* const* peers,
                                            const char* const* names,
                                            std::size_t n_peers)
{
  for (std::size_t k = 0; k < n_peers; ++k)
    checkSameShape(ref, *peers[k], names[k]);
  const int32_t nx = static_cast<int32_t>(ref.width());
  const int32_t ny = static_cast<int32_t>(ref.height());
  if (nx < 3 || ny < 3)
    throw std::invalid_argument("Dynlib: grid must be at least 3x3");
  return {nx, ny};
}

}  // namespace

// ---------------------------------------------------------------------------
// Front detection
// ---------------------------------------------------------------------------

std::vector<FrontLine> detectFrontsMaxGrad(const Fmi::Matrix<double>& field,
                                           const Fmi::Matrix<double>& u,
                                           const Fmi::Matrix<double>& v,
                                           const Fmi::Matrix<double>& dx,
                                           const Fmi::Matrix<double>& dy,
                                           const FrontOptions& options)
{
  const Fmi::Matrix<double>* peers[] = {&u, &v, &dx, &dy};
  const char* names[] = {"u", "v", "dx", "dy"};
  auto [nx, ny] = checkAndGetDims(field, peers, names, 4);

  const int32_t no = static_cast<int32_t>(options.max_points_per_type);
  const int32_t nf = lineOffsetSlots(options.max_lines_per_type);

  std::vector<double> pts(static_cast<std::size_t>(3) * no * 3);
  std::vector<double> off(static_cast<std::size_t>(3) * nf);

  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(options.cyclic_ew);
    const LinePointLimit limit(
        options.max_candidate_points, options.max_points_per_type, options.max_lines_per_type);
    dynlib_detect_fronts_maxgrad(nx, ny, no, nf,
                                 &field(0, 0), &u(0, 0), &v(0, 0),
                                 &dx(0, 0), &dy(0, 0),
                                 pts.data(), off.data(),
                                 options.intensity_threshold,
                                 options.speed_threshold,
                                 options.smoothing_passes);
    limit.check();
  }

  return decodeTypedFronts(off.data(), pts.data(), nf, no, options.max_lines_per_type);
}

std::vector<FrontLine> detectFrontsMaxCurv(const Fmi::Matrix<double>& field,
                                           const Fmi::Matrix<double>& u,
                                           const Fmi::Matrix<double>& v,
                                           const Fmi::Matrix<double>& dx,
                                           const Fmi::Matrix<double>& dy,
                                           const FrontOptions& options)
{
  const Fmi::Matrix<double>* peers[] = {&u, &v, &dx, &dy};
  const char* names[] = {"u", "v", "dx", "dy"};
  auto [nx, ny] = checkAndGetDims(field, peers, names, 4);

  const int32_t no = static_cast<int32_t>(options.max_points_per_type);
  const int32_t nf = lineOffsetSlots(options.max_lines_per_type);

  std::vector<double> pts(static_cast<std::size_t>(3) * no * 3);
  std::vector<double> off(static_cast<std::size_t>(3) * nf);

  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(options.cyclic_ew);
    const LinePointLimit limit(
        options.max_candidate_points, options.max_points_per_type, options.max_lines_per_type);
    dynlib_detect_fronts_maxcurv(nx, ny, no, nf,
                                 &field(0, 0), &u(0, 0), &v(0, 0),
                                 &dx(0, 0), &dy(0, 0),
                                 pts.data(), off.data(),
                                 options.intensity_threshold,
                                 options.speed_threshold,
                                 options.smoothing_passes);
    limit.check();
  }

  return decodeTypedFronts(off.data(), pts.data(), nf, no, options.max_lines_per_type);
}

// ---------------------------------------------------------------------------
// Jet axes and line detectors
// ---------------------------------------------------------------------------

namespace
{
// kind_code 0 = jet axes, 1 = convergence, 2 = deformation, 3 = vorticity,
// 4 = jet axes with ff>=30 m/s mask.
std::vector<LineFeature> runLineDetector(int32_t kind_code,
                                         const Fmi::Matrix<double>& u,
                                         const Fmi::Matrix<double>& v,
                                         const Fmi::Matrix<double>& dx,
                                         const Fmi::Matrix<double>& dy,
                                         const LineOptions& options)
{
  const Fmi::Matrix<double>* peers[] = {&v, &dx, &dy};
  const char* names[] = {"v", "dx", "dy"};
  auto [nx, ny] = checkAndGetDims(u, peers, names, 3);

  const int32_t no = static_cast<int32_t>(options.max_points);
  // One extra offset slot: the end of the last line is stored after the offsets of the lines.
  // The jet axis detectors use upstream line_locate, see lineOffsetSlots.
  const bool jet_axes = (kind_code == 0 || kind_code == 4);
  const int32_t nf =
      (jet_axes ? lineOffsetSlots(options.max_lines) : static_cast<int32_t>(options.max_lines) + 1);

  std::vector<double> pts(static_cast<std::size_t>(no) * 3);
  std::vector<double> off(static_cast<std::size_t>(nf));

  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(options.cyclic_ew);
    const LinePointLimit limit(options.max_candidate_points, options.max_points, options.max_lines);
    if (jet_axes)
    {
      const int32_t variant = (kind_code == 4 ? 1 : 0);
      dynlib_detect_jet_axes(variant, nx, ny, no, nf,
                             &u(0, 0), &v(0, 0), &dx(0, 0), &dy(0, 0),
                             pts.data(), off.data(), options.smoothing_passes);
    }
    else
      dynlib_detect_lines(kind_code, nx, ny, no, nf,
                          &u(0, 0), &v(0, 0), &dx(0, 0), &dy(0, 0),
                          pts.data(), off.data(), options.smoothing_passes);
    limit.check();
  }

  return decodeLines(off.data(), pts.data(), nf, no, options.max_lines);
}
}  // namespace

std::vector<LineFeature> detectJetAxes(const Fmi::Matrix<double>& u,
                                       const Fmi::Matrix<double>& v,
                                       const Fmi::Matrix<double>& dx,
                                       const Fmi::Matrix<double>& dy,
                                       const LineOptions& options)
{
  return runLineDetector(0, u, v, dx, dy, options);
}

std::vector<LineFeature> detectJetAxesFFThres(const Fmi::Matrix<double>& u,
                                              const Fmi::Matrix<double>& v,
                                              const Fmi::Matrix<double>& dx,
                                              const Fmi::Matrix<double>& dy,
                                              const LineOptions& options)
{
  return runLineDetector(4, u, v, dx, dy, options);
}

std::vector<LineFeature> detectConvergenceLines(const Fmi::Matrix<double>& u,
                                                const Fmi::Matrix<double>& v,
                                                const Fmi::Matrix<double>& dx,
                                                const Fmi::Matrix<double>& dy,
                                                const LineOptions& options)
{
  return runLineDetector(1, u, v, dx, dy, options);
}

std::vector<LineFeature> detectDeformationLines(const Fmi::Matrix<double>& u,
                                                const Fmi::Matrix<double>& v,
                                                const Fmi::Matrix<double>& dx,
                                                const Fmi::Matrix<double>& dy,
                                                const LineOptions& options)
{
  return runLineDetector(2, u, v, dx, dy, options);
}

std::vector<LineFeature> detectVorticityLines(const Fmi::Matrix<double>& u,
                                              const Fmi::Matrix<double>& v,
                                              const Fmi::Matrix<double>& dx,
                                              const Fmi::Matrix<double>& dy,
                                              const LineOptions& options)
{
  return runLineDetector(3, u, v, dx, dy, options);
}

// ---------------------------------------------------------------------------
// Rossby wave breaking (gradient-reversal)
// ---------------------------------------------------------------------------

RwbResult detectRossbyWaveBreakingGradRev(const Fmi::Matrix<double>& field,
                                          const std::vector<double>& latitudes,
                                          const Fmi::Matrix<double>& dx,
                                          const Fmi::Matrix<double>& dy,
                                          const RwbOptions& options,
                                          const Fmi::Matrix<double>* mask)
{
  const Fmi::Matrix<double>* peers[] = {&dx, &dy};
  const char* names[] = {"dx", "dy"};
  auto [nx, ny] = checkAndGetDims(field, peers, names, 2);

  if (latitudes.size() != static_cast<std::size_t>(ny))
    throw std::invalid_argument("Dynlib: latitudes length must equal field.height()");

  if (options.ddy_thres < 0.0)
    throw std::invalid_argument("Dynlib: RwbOptions.ddy_thres must be non-negative");

  Fmi::Matrix<double> mask_all(nx, ny);
  if (mask != nullptr)
  {
    checkSameShape(field, *mask, "mask");
  }
  else
  {
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        mask_all(i, j) = 1.0;
  }

  RwbResult out;
  out.anticyclonic_flag = Fmi::Matrix<double>(nx, ny);
  out.cyclonic_flag = Fmi::Matrix<double>(nx, ny);
  out.anticyclonic_gradmag = Fmi::Matrix<double>(nx, ny);
  out.cyclonic_gradmag = Fmi::Matrix<double>(nx, ny);
  out.anticyclonic_dfield_dy = Fmi::Matrix<double>(nx, ny);
  out.cyclonic_dfield_dy = Fmi::Matrix<double>(nx, ny);
  out.tested = Fmi::Matrix<double>(nx, ny);

  const double* mask_ptr = (mask != nullptr ? &(*mask)(0, 0) : &mask_all(0, 0));

  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(options.cyclic_ew);
    dynlib_detect_rwb_grad_rev(nx, ny,
                               &field(0, 0), mask_ptr, latitudes.data(),
                               options.ddy_thres,
                               &dx(0, 0), &dy(0, 0),
                               &out.anticyclonic_flag(0, 0),
                               &out.cyclonic_flag(0, 0),
                               &out.anticyclonic_gradmag(0, 0),
                               &out.cyclonic_gradmag(0, 0),
                               &out.anticyclonic_dfield_dy(0, 0),
                               &out.cyclonic_dfield_dy(0, 0),
                               &out.tested(0, 0));
  }

  // Upstream assumes a zero gradient where it is not defined, but the gradient is NaN on the
  // first and last row and next to a missing value. The NaN then falls into the cyclonic
  // branch. Such cells are untested, like the first and last column.
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      if (std::isnan(out.cyclonic_gradmag(i, j)) || std::isnan(out.cyclonic_dfield_dy(i, j)))
      {
        out.cyclonic_flag(i, j) = 0.0;
        out.cyclonic_gradmag(i, j) = 0.0;
        out.cyclonic_dfield_dy(i, j) = 0.0;
        out.tested(i, j) = 0.0;
      }
  return out;
}

// ---------------------------------------------------------------------------
// Cyclone / precipitation-blob helpers (shared sort step)
// ---------------------------------------------------------------------------

namespace
{
// Build the (sorted values, iis, jjs) triple from a field. `ascending`
// true sorts low-to-high (cyclones want this); false sorts high-to-low.
// The triple is what dynlib's cyclone / blob Fortran subroutines
// consume — they walk sorted_values in order, re-reading the full
// field for neighbour lookups.
struct SortedField
{
  std::vector<double> sorted_values;
  std::vector<int32_t> iis;
  std::vector<int32_t> jjs;
};

SortedField buildSortedField(const Fmi::Matrix<double>& field, bool ascending)
{
  const int32_t nx = static_cast<int32_t>(field.width());
  const int32_t ny = static_cast<int32_t>(field.height());
  const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

  std::vector<std::size_t> order(n);
  for (std::size_t k = 0; k < n; ++k)
    order[k] = k;

  const double* data = &field(0, 0);
  // NaN is sorted last in both orders. Comparing the values only would not be a strict weak
  // ordering when there are NaN values, and the valid values would not get sorted either.
  if (ascending)
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b)
              {
                if (std::isnan(data[a]) || std::isnan(data[b]))
                  return !std::isnan(data[a]) && std::isnan(data[b]);
                return data[a] < data[b];
              });
  else
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b)
              {
                if (std::isnan(data[a]) || std::isnan(data[b]))
                  return !std::isnan(data[a]) && std::isnan(data[b]);
                return data[a] > data[b];
              });

  SortedField out;
  out.sorted_values.resize(n);
  out.iis.resize(n);
  out.jjs.resize(n);
  for (std::size_t k = 0; k < n; ++k)
  {
    const std::size_t lin = order[k];
    out.sorted_values[k] = data[lin];
    out.iis[k] = static_cast<int32_t>(lin % static_cast<std::size_t>(nx));
    out.jjs[k] = static_cast<int32_t>(lin / static_cast<std::size_t>(nx));
  }
  return out;
}
}  // namespace

namespace
{
// The number of result slots the cyclone and blob detectors need. Upstream numbers every
// candidate centre without comparing the count with the size of its result arrays, so the
// arrays must hold the largest possible number of candidates instead of the number of
// features the caller wants. A new candidate is a cell with no marked cell among its eight
// neighbours and is itself marked, so two candidates are never neighbours.
int32_t maxCandidates(int32_t nx, int32_t ny)
{
  return ((nx + 1) / 2) * ((ny + 1) / 2);
}
}  // namespace

// ---------------------------------------------------------------------------
// Cyclone detection
// ---------------------------------------------------------------------------

CycloneResult detectCyclonesByContour(const Fmi::Matrix<double>& msl,
                                      const Fmi::Matrix<double>& orography,
                                      const std::vector<double>& longitudes,
                                      const std::vector<double>& latitudes,
                                      const Fmi::Matrix<double>& dx,
                                      const Fmi::Matrix<double>& dy,
                                      const CycloneOptions& options)
{
  const Fmi::Matrix<double>* peers[] = {&orography, &dx, &dy};
  const char* names[] = {"orography", "dx", "dy"};
  auto [nx, ny] = checkAndGetDims(msl, peers, names, 3);

  if (longitudes.size() != static_cast<std::size_t>(nx))
    throw std::invalid_argument("Dynlib: longitudes length must equal msl.width()");
  if (latitudes.size() != static_cast<std::size_t>(ny))
    throw std::invalid_argument("Dynlib: latitudes length must equal msl.height()");

  const int32_t nn = maxCandidates(nx, ny);

  auto sorted = buildSortedField(msl, /*ascending=*/true);

  // Upstream takes a cell as a cyclone centre only if it is lower than all its neighbours. A
  // minimum shared by two or more cells (pressures rounded in packing, or a flat field) is
  // therefore never a centre: its cells are discarded, and the discarding spreads to every
  // cell that touches them later. Equal values are made distinct in the sorted order by the
  // smallest possible steps so that the first cell of a shared minimum is the centre.
  Fmi::Matrix<double> field = msl;
  for (std::size_t k = 1; k < sorted.sorted_values.size(); ++k)
  {
    const double previous = sorted.sorted_values[k - 1];
    if (std::isnan(sorted.sorted_values[k]))
      break;  // missing values are last
    if (sorted.sorted_values[k] <= previous)
    {
      sorted.sorted_values[k] = std::nextafter(previous, std::numeric_limits<double>::infinity());
      field(sorted.iis[k], sorted.jjs[k]) = sorted.sorted_values[k];
    }
  }

  CycloneResult out;
  out.mask = Fmi::Matrix<double>(nx, ny);
  std::vector<double> meta(static_cast<std::size_t>(5) * static_cast<std::size_t>(nn), 0.0);

  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(options.cyclic_ew);
    dynlib_detect_cyclones(nx, ny, nn,
                           &field(0, 0),
                           sorted.sorted_values.data(),
                           sorted.iis.data(),
                           sorted.jjs.data(),
                           &orography(0, 0),
                           longitudes.data(),
                           latitudes.data(),
                           &dx(0, 0), &dy(0, 0),
                           options.min_size_km2,
                           options.max_size_km2,
                           options.max_orography_m,
                           options.min_distance_km,
                           options.min_prominence,
                           &out.mask(0, 0),
                           meta.data());
  }

  // New mask value for each upstream slot (1-based), zero for rejected candidates
  std::vector<double> new_id(static_cast<std::size_t>(nn) + 1, 0.0);

  for (int32_t m = 0; m < nn; ++m)
  {
    const double lat = meta[m * 5 + 0];
    const double lon = meta[m * 5 + 1];
    const double minv = meta[m * 5 + 2];
    const double outer = meta[m * 5 + 3];
    const double size = meta[m * 5 + 4];
    // Upstream zero-initialises unused slots, and also zeroes in place the candidates that
    // fail the prominence or size test: valid cyclones may follow a zero slot.
    if (lat == 0.0 && lon == 0.0 && minv == 0.0 && outer == 0.0 && size == 0.0)
      continue;
    // The candidates are in order of depth: the deepest max_cyclones are returned
    if (out.cyclones.size() >= options.max_cyclones)
      break;
    out.cyclones.push_back({lat, lon, minv, outer, size});
    new_id[m + 1] = static_cast<double>(out.cyclones.size());
  }

  // Renumber the mask so that cell value k marks the (k-1)-th returned cyclone
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
    {
      const double id = out.mask(i, j);
      out.mask(i, j) = (id >= 1.0 && id <= nn ? new_id[static_cast<std::size_t>(id)] : 0.0);
    }
  return out;
}

// ---------------------------------------------------------------------------
// Precipitation blob detection
// ---------------------------------------------------------------------------

BlobResult detectPrecipitationBlobs(const Fmi::Matrix<double>& precip,
                                    const std::vector<double>& longitudes,
                                    const std::vector<double>& latitudes,
                                    const Fmi::Matrix<double>& dx,
                                    const Fmi::Matrix<double>& dy,
                                    const BlobOptions& options)
{
  const Fmi::Matrix<double>* peers[] = {&dx, &dy};
  const char* names[] = {"dx", "dy"};
  auto [nx, ny] = checkAndGetDims(precip, peers, names, 2);

  if (longitudes.size() != static_cast<std::size_t>(nx))
    throw std::invalid_argument("Dynlib: longitudes length must equal precip.width()");
  if (latitudes.size() != static_cast<std::size_t>(ny))
    throw std::invalid_argument("Dynlib: latitudes length must equal precip.height()");

  const int32_t nn = maxCandidates(nx, ny);

  // Upstream triggers on `val < 0` in the sorted array. Build a
  // sign-flipped ascending sort so that the strongest precipitation
  // cells end up first as the most negative entries.
  Fmi::Matrix<double> neg(nx, ny);
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      neg(i, j) = -precip(i, j);
  const auto sorted = buildSortedField(neg, /*ascending=*/true);

  BlobResult out;
  out.mask = Fmi::Matrix<double>(nx, ny);
  std::vector<double> meta(static_cast<std::size_t>(5) * static_cast<std::size_t>(nn), 0.0);

  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(options.cyclic_ew);
    dynlib_detect_blobs(nx, ny, nn,
                        &precip(0, 0),
                        sorted.sorted_values.data(),
                        sorted.iis.data(),
                        sorted.jjs.data(),
                        longitudes.data(),
                        latitudes.data(),
                        &dx(0, 0), &dy(0, 0),
                        options.min_distance_km,
                        &out.mask(0, 0),
                        meta.data());
  }

  for (int32_t m = 0; m < nn; ++m)
  {
    const double lat = meta[m * 5 + 0];
    const double lon = meta[m * 5 + 1];
    const double peak = -meta[m * 5 + 2];   // flip sign back
    const double outer = -meta[m * 5 + 3];
    const double size = meta[m * 5 + 4];
    // The blobs are in order of peak value: the strongest max_blobs are returned
    if ((lat == 0.0 && lon == 0.0 && size == 0.0) || out.blobs.size() >= options.max_blobs)
      break;
    out.blobs.push_back({lat, lon, peak, outer, size});
  }

  // Remove the blobs that were not returned from the mask
  const double nblobs = static_cast<double>(out.blobs.size());
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      if (out.mask(i, j) > nblobs)
        out.mask(i, j) = 0.0;
  return out;
}

// ---------------------------------------------------------------------------
// Blocking indicator
// ---------------------------------------------------------------------------

Fmi::Matrix<double> blockingIndicator(const Fmi::Matrix<double>& field,
                                      const std::vector<double>& latitudes,
                                      const Fmi::Matrix<double>& dx,
                                      const Fmi::Matrix<double>& dy,
                                      bool cyclic_ew)
{
  const Fmi::Matrix<double>* peers[] = {&dx, &dy};
  const char* names[] = {"dx", "dy"};
  auto [nx, ny] = checkAndGetDims(field, peers, names, 2);

  if (latitudes.size() != static_cast<std::size_t>(ny))
    throw std::invalid_argument("Dynlib: latitudes length must equal field.height()");

  // Upstream block_dj = 30 rows north and south and block_di = 15 columns on each side
  // (config.f90); upstream leaves smaller grids silently zero or indexes outside them
  constexpr int kBlockRows = 2 * 30 + 1;
  constexpr int kBlockColumns = 2 * 15 + 1;
  if (ny < kBlockRows || nx < kBlockColumns)
    throw std::invalid_argument("Dynlib: blockingIndicator needs a grid of at least " +
                                std::to_string(kBlockRows) + " rows and " +
                                std::to_string(kBlockColumns) + " columns, got " +
                                std::to_string(ny) + " rows and " + std::to_string(nx) +
                                " columns");

  Fmi::Matrix<double> out(nx, ny);
  {
    const std::scoped_lock lock(fortran_mutex());
    const CyclicEastWest cyclic(cyclic_ew);
    dynlib_block_indicator(nx, ny,
                           &field(0, 0), &dx(0, 0), &dy(0, 0),
                           &out(0, 0));
  }

  // Upstream subtracts the mean of the following rows from the mean of the preceding rows,
  // which is north minus south only for rows from north to south
  if (latitudes.front() < latitudes.back())
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        if (out(i, j) != 0.0)
          out(i, j) = -out(i, j);
  return out;
}

// ---------------------------------------------------------------------------
// Grid helpers
// ---------------------------------------------------------------------------

bool isCyclicEastWest(std::size_t nx, double dlon)
{
  // The step is often a rounded float (0.1, 1/12): allow a small relative error in the total
  const double span = static_cast<double>(nx) * std::abs(dlon);
  return nx >= 3 && std::abs(span - 360.0) < 1e-5 * 360.0;
}

void latLonDoubleGridSpacing(std::size_t nx,
                             std::size_t ny,
                             double lat0,
                             double dlat,
                             Fmi::Matrix<double>& dx,
                             Fmi::Matrix<double>& dy)
{
  // dx(i,j) = 2 * R * cos(lat_j) * dlon_rad
  // dy(i,j) = 2 * R * dlat_rad (independent of i,j on a regular grid)
  // The longitude spacing is taken to be as large as the latitude spacing, but columns run from
  // west to east also when rows run from north to south (dlat < 0)
  const double dlon_rad = (2.0 * kPi / 360.0) * std::abs(dlat);
  const double dlat_rad = (2.0 * kPi / 360.0) * dlat;
  const double dy_const = 2.0 * kEarthRadius * dlat_rad;

  dx = Fmi::Matrix<double>(static_cast<int>(nx), static_cast<int>(ny));
  dy = Fmi::Matrix<double>(static_cast<int>(nx), static_cast<int>(ny));

  for (int j = 0; j < static_cast<int>(ny); ++j)
  {
    const double lat_j = lat0 + j * dlat;
    const double lat_r = (2.0 * kPi / 360.0) * lat_j;
    const double dx_j = 2.0 * kEarthRadius * std::cos(lat_r) * dlon_rad;
    for (int i = 0; i < static_cast<int>(nx); ++i)
    {
      dx(i, j) = dx_j;
      dy(i, j) = dy_const;
    }
  }
}

}  // namespace Dynlib
}  // namespace Fmi
