// Copyright (c) 2026 Angel Soriano
// Licensed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1)
//
// Calibration of the intensity (reflectivity) map from the scans of the map itself: range
// correction table, intensity limits and noise. No material has to be known.

#ifndef SLAM_TOOLBOX__INTENSITY_CALIBRATION_HPP_
#define SLAM_TOOLBOX__INTENSITY_CALIBRATION_HPP_

#include <string>
#include <vector>

#include "karto_sdk/Karto.h"

namespace intensity_calibration
{

struct Result
{
  bool success = false;
  std::string error;              // why it failed, if it did
  karto::IntensityGridConfig config;  // the given one, with the new table and limits
  bool range_table_fitted = false;    // false: the table of the given configuration is kept
  // Distance (m) up to which both halves of the scans give the same table. Farther away
  // the table is an extrapolation. 0 if the table was not fitted.
  double reliable_range = 0.0;
  double sigma = 0.0;             // noise of a reading against the map, in units [0, 100]
  std::size_t readings = 0;       // readings used
};

/**
 * Calibrates the intensity map.
 * - Range table: a cell is seen from several distances and its material does not change, so
 *   log(intensity) = material(cell) + g(range). g comes from the differences inside each cell.
 *   Glancing hits do not count: they are the ones that the errors of the map misplace most.
 * - Limits: percentiles 1 and 99 of the corrected readings.
 * - Noise: readings of one half of the scans against the map made with the other half.
 * @param scans scans of the map, at their corrected poses
 * @param grid occupancy grid made with those scans
 * @param config current configuration (strategy, minimum count and fallback table)
 */
Result calibrate(
  const karto::LocalizedRangeScanVector & scans, const karto::OccupancyGrid & grid,
  const karto::IntensityGridConfig & config);

/**
 * Text of the intensity_calibration block of the YAML file of the intensity map.
 * @param sigma noise, not written if it is not positive
 * @param reliable_range not written if it is not positive
 */
std::string toYaml(
  const karto::IntensityGridConfig & config, double sigma, double reliable_range);

}  // namespace intensity_calibration

#endif  // SLAM_TOOLBOX__INTENSITY_CALIBRATION_HPP_
