// Copyright (c) 2026 Angel Soriano
// Licensed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1)

#include "slam_toolbox/intensity_calibration.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <sstream>
#include <unordered_map>

#include <Eigen/Dense>

namespace intensity_calibration
{

namespace
{

// distances (m) of the range table
const std::vector<double> kKnots =
{0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0};
constexpr double kSmoothness = 3.0;       // of the table, against the readings
constexpr int kFitIterations = 6;         // of the robust fit
constexpr int kBlockScans = 10;           // consecutive scans that go to the same half
constexpr std::size_t kMinReadings = 1000;
constexpr double kMinKnotReadings = 50.0;  // in cells also seen from other distances
constexpr double kMaxTableChange = 0.2;    // relative, between the halves
// Beams that hit a wall at a larger angle from its normal do not count for the table: the
// error of the poses of the map moves them, above all the far ones, to cells that are not theirs
constexpr double kMaxIncidence = 70.0 * M_PI / 180.0;
constexpr int kNormalBeams = 2;           // beams to each side that give the direction of the wall
constexpr unsigned int kMinCellReadings = 3;  // of the map the noise is measured against

struct Reading
{
  int cell;       // occupied cell
  double range;
  double raw;
  bool half;      // half of the scans it belongs to
  bool exact;     // ends in the cell itself (it is part of the map), not in a neighbour
  bool frontal;   // hits the wall at less than kMaxIncidence from its normal
};

// Occupied cell of an end point: its own or the closest one around it. -1 if none.
int occupiedCell(
  const karto::OccupancyGrid & grid, const karto::Vector2<kt_double> & point, bool & exact)
{
  const karto::Vector2<kt_int32s> c = grid.WorldToGrid(point);
  int best = -1;
  double best_distance = std::numeric_limits<double>::max();
  exact = false;
  for (int dy = -1; dy <= 1; dy++) {
    for (int dx = -1; dx <= 1; dx++) {
      const karto::Vector2<kt_int32s> n(c.GetX() + dx, c.GetY() + dy);
      if (!grid.IsValidGridIndex(n)) {
        continue;
      }
      const int index = grid.GridIndex(n, false);
      if (grid.GetDataPointer()[index] != karto::GridStates_Occupied) {
        continue;
      }
      if (dx == 0 && dy == 0) {
        exact = true;
        return index;
      }
      const double distance = grid.GridToWorld(n).SquaredDistance(point);
      if (distance < best_distance) {
        best_distance = distance;
        best = index;
      }
    }
  }
  return best;
}

// Whether a beam hits the wall at less than kMaxIncidence from its normal
bool isFrontal(
  const karto::PointVectorDouble & points, const karto::Vector2<kt_double> & sensor,
  std::size_t i)
{
  if (i < kNormalBeams || i + kNormalBeams >= points.size()) {
    return false;
  }
  const karto::Vector2<kt_double> wall = points[i + kNormalBeams] - points[i - kNormalBeams];
  const karto::Vector2<kt_double> beam = points[i] - sensor;
  const double along = std::fabs(wall.GetX() * beam.GetX() + wall.GetY() * beam.GetY());
  // false with NaN (neighbours without return)
  return along < std::sin(kMaxIncidence) * wall.Length() * beam.Length();
}

std::vector<Reading> collect(
  const karto::LocalizedRangeScanVector & scans, const karto::OccupancyGrid & grid)
{
  std::vector<Reading> readings;
  int k = 0;
  for (karto::LocalizedRangeScan * scan : scans) {
    if (scan == nullptr || !scan->HasIntensityReadings()) {
      continue;
    }
    const bool half = (k++ / kBlockScans) % 2 == 1;
    const karto::LaserRangeFinder * laser = scan->GetLaserRangeFinder();
    const kt_float * intensities = scan->GetIntensityReadings();
    const kt_double * ranges = scan->GetRangeReadings();
    const karto::PointVectorDouble & points = scan->GetPointReadings(false);
    const karto::Vector2<kt_double> sensor = scan->GetSensorPose().GetPosition();
    for (std::size_t i = 0; i < points.size(); i++) {
      // the comparisons also discard NaN
      if (!(ranges[i] > laser->GetMinimumRange()) || !(ranges[i] < laser->GetMaximumRange()) ||
        !(ranges[i] < laser->GetRangeThreshold() - karto::KT_TOLERANCE) ||
        !(intensities[i] > 0.0) || !std::isfinite(intensities[i]))
      {
        continue;
      }
      bool exact;
      const int cell = occupiedCell(grid, points[i], exact);
      if (cell >= 0) {
        readings.push_back(
          {cell, ranges[i], intensities[i], half, exact, isFrontal(points, sensor, i)});
      }
    }
  }
  return readings;
}

struct Table
{
  Eigen::VectorXd log_gain;  // at each knot
  Eigen::VectorXd support;   // readings around each knot, in cells seen from other distances
};

// Weighted robust fit of log(raw) = material(cell) + g(range), g linear between knots.
Table fitTable(const std::vector<Reading> & all, const std::vector<double> & knots, int half)
{
  std::vector<const Reading *> readings;
  for (const Reading & r : all) {
    if (r.frontal && (half < 0 || r.half == (half == 1))) {
      readings.push_back(&r);
    }
  }
  const std::size_t n = readings.size();
  const int m = knots.size();
  if (n == 0) {
    return {Eigen::VectorXd::Zero(m), Eigen::VectorXd::Zero(m)};
  }
  std::unordered_map<int, int> ids;
  std::vector<int> cell(n), knot(n);
  std::vector<double> share(n), y(n), weight(n, 1.0), residual(n);
  for (std::size_t i = 0; i < n; i++) {
    cell[i] = ids.emplace(readings[i]->cell, ids.size()).first->second;
    const double r = std::clamp(readings[i]->range, knots.front(), knots.back());
    const int k = std::clamp<int>(
      std::upper_bound(knots.begin(), knots.end(), r) - knots.begin() - 1, 0, m - 2);
    knot[i] = k;
    share[i] = (r - knots[k]) / (knots[k + 1] - knots[k]);
    y[i] = std::log(readings[i]->raw);
  }

  // smoothness: second difference in log(range). It also fills the knots without readings
  Eigen::MatrixXd smooth = Eigen::MatrixXd::Zero(m - 2, m);
  for (int i = 0; i < m - 2; i++) {
    const double a = std::log(knots[i + 1] / knots[i]);
    const double b = std::log(knots[i + 2] / knots[i + 1]);
    smooth(i, i) = 1.0 / a;
    smooth(i, i + 1) = -1.0 / a - 1.0 / b;
    smooth(i, i + 2) = 1.0 / b;
  }
  const Eigen::MatrixXd prior =
    kSmoothness * smooth.transpose() * smooth + 1e-6 * Eigen::MatrixXd::Identity(m, m);

  Table table;
  table.log_gain = Eigen::VectorXd::Zero(m);
  for (int iteration = 0; iteration < kFitIterations; iteration++) {
    // mean of every column in each cell: what is left after removing it is not the material
    Eigen::MatrixXd mean_b = Eigen::MatrixXd::Zero(m, ids.size());
    Eigen::VectorXd mean_y = Eigen::VectorXd::Zero(ids.size());
    Eigen::VectorXd total = Eigen::VectorXd::Zero(ids.size());
    for (std::size_t i = 0; i < n; i++) {
      mean_b(knot[i], cell[i]) += weight[i] * (1.0 - share[i]);
      mean_b(knot[i] + 1, cell[i]) += weight[i] * share[i];
      mean_y(cell[i]) += weight[i] * y[i];
      total(cell[i]) += weight[i];
    }
    for (std::size_t c = 0; c < ids.size(); c++) {
      mean_b.col(c) /= total(c);
      mean_y(c) /= total(c);
    }
    // normal equations: sum of w b b' minus the part of the cell means
    Eigen::MatrixXd A = prior;
    Eigen::VectorXd v = Eigen::VectorXd::Zero(m);
    table.support = Eigen::VectorXd::Zero(m);
    for (std::size_t i = 0; i < n; i++) {
      const int k = knot[i];
      const double b0 = 1.0 - share[i], b1 = share[i], w = weight[i];
      A(k, k) += w * b0 * b0;
      A(k, k + 1) += w * b0 * b1;
      A(k + 1, k) += w * b0 * b1;
      A(k + 1, k + 1) += w * b1 * b1;
      v(k) += w * b0 * (y[i] - mean_y(cell[i]));
      v(k + 1) += w * b1 * (y[i] - mean_y(cell[i]));
      table.support(k) += w * b0 * (1.0 - mean_b(k, cell[i]));
      table.support(k + 1) += w * b1 * (1.0 - mean_b(k + 1, cell[i]));
    }
    A.noalias() -= mean_b * total.asDiagonal() * mean_b.transpose();
    table.log_gain = A.ldlt().solve(v);

    // Huber weights: edges and glancing hits count less
    std::vector<double> absolute(n);
    for (std::size_t i = 0; i < n; i++) {
      const int k = knot[i];
      residual[i] = y[i] - mean_y(cell[i]) -
        (1.0 - share[i]) * table.log_gain(k) - share[i] * table.log_gain(k + 1) +
        mean_b.col(cell[i]).dot(table.log_gain);
      absolute[i] = std::fabs(residual[i]);
    }
    std::nth_element(absolute.begin(), absolute.begin() + n / 2, absolute.end());
    const double scale = 1.4826 * absolute[n / 2] + 1e-9;
    for (std::size_t i = 0; i < n; i++) {
      weight[i] = std::min(1.0, 1.5 * scale / std::max(std::fabs(residual[i]), 1e-12));
    }
  }
  return table;
}

// Distance up to which the tables of the two halves agree, 0 if they never do.
double reliableRange(
  const Table & a, const Table & b, const std::vector<double> & knots)
{
  const Eigen::VectorXd support = a.support.cwiseMin(b.support);
  if (support.sum() <= 0.0) {
    return 0.0;
  }
  // the table is relative: its level is free
  Eigen::VectorXd change = a.log_gain - b.log_gain;
  change.array() -= change.dot(support) / support.sum();
  double reliable = 0.0;
  bool started = false;
  for (std::size_t i = 0; i < knots.size(); i++) {
    const bool good = support(i) >= kMinKnotReadings &&
      std::fabs(change(i)) < std::log(1.0 + kMaxTableChange);
    if (good) {
      reliable = knots[i];
      started = true;
    } else if (started && knots[i] > 1.0) {
      break;
    }
  }
  return reliable;
}

double percentile(std::vector<double> & values, double fraction)
{
  auto it = values.begin() + static_cast<std::size_t>(fraction * (values.size() - 1));
  std::nth_element(values.begin(), it, values.end());
  return *it;
}

// Standard deviation of the readings of each half against the map of the other one. It is the
// total deviation: a robust one would ignore the odd readings, that the localizer will see.
double noise(const std::vector<Reading> & readings, const karto::IntensityGridConfig & config)
{
  struct Cell
  {
    double value[2] = {0.0, 0.0};
    unsigned int count[2] = {0, 0};
  };
  auto normalized = [&config](const Reading & r) {
      return 100.0 * (std::clamp(
               r.raw / config.GetRangeGain(r.range), config.minIntensity, config.maxIntensity) -
             config.minIntensity) / (config.maxIntensity - config.minIntensity);
    };
  std::unordered_map<int, Cell> map;
  for (const Reading & r : readings) {
    if (!r.exact) {
      continue;
    }
    Cell & cell = map[r.cell];
    double & value = cell.value[r.half];
    switch (config.strategy) {
      case karto::IntensityStrategy_Max: value = std::max(value, normalized(r)); break;
      case karto::IntensityStrategy_Latest: value = normalized(r); break;
      default: value += normalized(r); break;
    }
    cell.count[r.half]++;
  }
  double sum = 0.0, squares = 0.0;
  std::size_t n = 0;
  for (const Reading & r : readings) {
    const auto it = map.find(r.cell);
    if (it == map.end() || it->second.count[!r.half] < kMinCellReadings) {
      continue;
    }
    double expected = it->second.value[!r.half];
    if (config.strategy == karto::IntensityStrategy_Mean) {
      expected /= it->second.count[!r.half];
    }
    const double error = normalized(r) - expected;
    sum += error;
    squares += error * error;
    n++;
  }
  if (n < kMinReadings) {
    return 0.0;
  }
  return std::sqrt(std::max(0.0, squares / n - (sum / n) * (sum / n)));
}

}  // namespace

Result calibrate(
  const karto::LocalizedRangeScanVector & scans, const karto::OccupancyGrid & grid,
  const karto::IntensityGridConfig & config)
{
  Result result;
  result.config = config;
  const std::vector<Reading> readings = collect(scans, grid);
  result.readings = readings.size();
  const std::size_t second =
    std::count_if(readings.begin(), readings.end(), [](const Reading & r) {return r.half;});
  if (std::min(second, readings.size() - second) < kMinReadings) {
    result.error = "too few readings with intensity on the walls of the map (" +
      std::to_string(readings.size()) + ")";
    return result;
  }

  // table up to the first knot beyond the farthest reading
  double farthest = 0.0;
  for (const Reading & r : readings) {
    farthest = std::max(farthest, r.range);
  }
  std::vector<double> knots;
  for (const double k : kKnots) {
    knots.push_back(k);
    if (k >= farthest && knots.size() >= 4) {
      break;
    }
  }
  const double reliable =
    reliableRange(fitTable(readings, knots, 0), fitTable(readings, knots, 1), knots);
  if (reliable > 1.0) {
    const Table table = fitTable(readings, knots, -1);
    const double reference =
      table.log_gain(std::find(knots.begin(), knots.end(), 1.0) - knots.begin());
    result.config.rangePoints = knots;
    result.config.rangeGains.clear();
    for (std::size_t i = 0; i < knots.size(); i++) {
      result.config.rangeGains.push_back(std::exp(table.log_gain(i) - reference));
    }
    result.range_table_fitted = true;
    result.reliable_range = std::min(reliable, farthest);
  }

  std::vector<double> corrected;
  corrected.reserve(readings.size());
  for (const Reading & r : readings) {
    corrected.push_back(r.raw / result.config.GetRangeGain(r.range));
  }
  result.config.minIntensity = percentile(corrected, 0.01);
  result.config.maxIntensity = percentile(corrected, 0.99);
  const auto raw = std::minmax_element(
    readings.begin(), readings.end(),
    [](const Reading & l, const Reading & r) {return l.raw < r.raw;});
  if (!(raw.second->raw > raw.first->raw) ||
    !(result.config.maxIntensity > (1.0 + 1e-3) * result.config.minIntensity))
  {
    result.error = "the laser always gives the same intensity";
  } else {
    result.sigma = noise(readings, result.config);
    if (result.sigma > 0.0) {
      result.success = true;
      return result;
    }
    result.error = "too few walls seen in both halves of the scans";
  }
  // failed: nothing of the given configuration changes
  result.config = config;
  result.range_table_fitted = false;
  result.reliable_range = 0.0;
  return result;
}

std::string toYaml(
  const karto::IntensityGridConfig & config, double sigma, double reliable_range)
{
  auto list = [](const std::vector<double> & values) {
      std::ostringstream s;
      s.imbue(std::locale::classic());
      s.precision(5);
      for (std::size_t i = 0; i < values.size(); i++) {
        s << (i == 0 ? "[" : ", ") << values[i];
      }
      s << (values.empty() ? "[]" : "]");
      return s.str();
    };
  std::ostringstream s;
  s.imbue(std::locale::classic());
  s.precision(8);
  s << "intensity_calibration:\n";
  s << "  min_intensity: " << config.minIntensity << "\n";
  s << "  max_intensity: " << config.maxIntensity << "\n";
  s.precision(4);
  if (sigma > 0.0) {
    s << "  sigma: " << sigma << "\n";
  }
  s << "  range_points: " << list(config.rangePoints) << "\n";
  s << "  range_gains: " << list(config.rangeGains) << "\n";
  if (reliable_range > 0.0) {
    s << "  reliable_range: " << reliable_range << "\n";
  }
  return s.str();
}

}  // namespace intensity_calibration
