// Copyright (c) 2026 Angel Soriano
// Licensed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1)
//
// Calibration of the intensity map: a room of known materials seen by a laser of known curve.

#include <gtest/gtest.h>

#include <cmath>
#include <functional>
#include <memory>
#include <random>
#include <string>

#include "slam_toolbox/intensity_calibration.hpp"

namespace
{

constexpr int kBeams = 541;
constexpr double kWidth = 14.0, kHeight = 6.0;    // of the room, with a corner at (0, 0)

// relative intensity of a same material at each distance
double curve(double range) {return 1.0 / (1.0 + 0.25 * range);}

// panels of 1 m of two materials around the room
double material(double x, double y)
{
  return static_cast<int>(std::floor(x + 0.5) + std::floor(y + 0.5)) % 2 == 0 ? 8000.0 : 16000.0;
}

class IntensityCalibrationTest : public ::testing::Test
{
protected:
  void makeScans(
    int count, double noise, std::function<double(double, double, double)> intensity,
    double yaw_error = 0.0, double position_error = 0.0)
  {
    const std::string name = "calibration_laser_" + std::to_string(counter_++);
    karto::LaserRangeFinder * laser = karto::LaserRangeFinder::CreateLaserRangeFinder(
      karto::LaserRangeFinder_Custom, karto::Name(name));
    laser->SetMinimumRange(0.1);
    laser->SetMaximumRange(30.0);
    laser->SetRangeThreshold(25.0);
    laser->SetMinimumAngle(-M_PI * 0.75);
    laser->SetMaximumAngle(M_PI * 0.75);
    laser->SetAngularResolution(1.5 * M_PI / (kBeams - 1));
    karto::SensorManager::GetInstance()->RegisterSensor(laser);
    std::mt19937 random(1);
    std::normal_distribution<double> normal;
    for (int k = 0; k < count; k++) {
      // several loops around the room, to see every wall from near and far
      const double s = 2.0 * M_PI * 3.0 * k / count;
      const double x = kWidth / 2 + (kWidth / 2 - 1.0) * std::cos(s);
      const double y = kHeight / 2 + (kHeight / 2 - 1.0) * std::sin(s);
      const double heading = std::remainder(2.7 * s, 2.0 * M_PI);
      karto::RangeReadingsVector ranges(kBeams);
      karto::IntensityReadingsVector intensities(kBeams);
      for (int i = 0; i < kBeams; i++) {
        const double a = heading - M_PI * 0.75 + i * 1.5 * M_PI / (kBeams - 1);
        const double c = std::cos(a), d = std::sin(a);
        const double rx = c > 0 ? (kWidth - x) / c : c < 0 ? -x / c : 1e9;
        const double ry = d > 0 ? (kHeight - y) / d : d < 0 ? -y / d : 1e9;
        ranges[i] = std::min(rx, ry);
        intensities[i] = intensity(x + ranges[i] * c, y + ranges[i] * d, ranges[i]) *
          std::exp(noise * normal(random));
      }
      auto * scan = new karto::LocalizedRangeScan(karto::Name(name), ranges, intensities);
      scan->SetOdometricPose(karto::Pose2(x, y, heading));
      scan->SetCorrectedPose(
        yaw_error > 0.0 ?
        karto::Pose2(
          x + position_error * normal(random), y + position_error * normal(random),
          heading + yaw_error * normal(random)) : karto::Pose2(x, y, heading));
      scans_.push_back(scan);
    }
  }

  std::unique_ptr<karto::OccupancyGrid> grid(const karto::IntensityGridConfig & config)
  {
    return std::unique_ptr<karto::OccupancyGrid>(
      karto::OccupancyGrid::CreateFromScans(scans_, 0.05, 2, 0.1, config));
  }

  void TearDown() override
  {
    for (auto * s : scans_) {
      delete s;
    }
  }

  karto::LocalizedRangeScanVector scans_;
  static int counter_;
};
int IntensityCalibrationTest::counter_ = 0;

karto::IntensityGridConfig enabled()
{
  karto::IntensityGridConfig config;
  config.enabled = true;
  return config;
}

}  // namespace

TEST_F(IntensityCalibrationTest, findsTheCurveOfTheLaser)
{
  makeScans(120, 0.05, [](double x, double y, double r) {return material(x, y) * curve(r);});
  const auto r = intensity_calibration::calibrate(scans_, *grid(enabled()), enabled());
  ASSERT_TRUE(r.success) << r.error;
  ASSERT_TRUE(r.range_table_fitted);
  ASSERT_TRUE(r.config.IsRangeTableValid());
  EXPECT_GE(r.reliable_range, 8.0);
  for (const double d : {1.5, 3.0, 5.0, 8.0}) {
    EXPECT_NEAR(r.config.GetRangeGain(d) / (curve(d) / curve(1.0)), 1.0, 0.05) << d << " m";
  }
  // limits: the two materials at 1 m, plus the noise
  EXPECT_NEAR(r.config.minIntensity / (8000.0 * curve(1.0)), 0.9, 0.1);
  EXPECT_NEAR(r.config.maxIntensity / (16000.0 * curve(1.0)), 1.1, 0.1);
}

// The poses of a real map have errors: far away, one degree moves the end point to other cells.
TEST_F(IntensityCalibrationTest, findsTheCurveWithErrorsInThePoses)
{
  makeScans(
    240, 0.05, [](double x, double y, double r) {return material(x, y) * curve(r);}, 0.015, 0.03);
  const auto r = intensity_calibration::calibrate(scans_, *grid(enabled()), enabled());
  ASSERT_TRUE(r.success) << r.error;
  ASSERT_TRUE(r.range_table_fitted);
  for (const double d : {2.0, 3.0, 5.0, 8.0}) {
    EXPECT_NEAR(r.config.GetRangeGain(d) / (curve(d) / curve(1.0)), 1.0, 0.10) << d << " m";
  }
}

TEST_F(IntensityCalibrationTest, theMapShowsTheMaterialsAfterCalibrating)
{
  makeScans(120, 0.05, [](double x, double y, double r) {return material(x, y) * curve(r);});
  // with the default limits every wall is saturated
  auto before = grid(enabled());
  const auto r = intensity_calibration::calibrate(scans_, *before, enabled());
  ASSERT_TRUE(r.success) << r.error;
  auto after = grid(r.config);
  auto at = [](const karto::OccupancyGrid & g, double x, double y) {
      return g.GetCellIntensity(
        g.GridIndex(g.WorldToGrid(karto::Vector2<kt_double>(x, y)), false));
    };
  EXPECT_DOUBLE_EQ(at(*before, 4.0, 0.0), 1.0);
  EXPECT_DOUBLE_EQ(at(*before, 5.0, 0.0), 1.0);
  EXPECT_LT(at(*after, 4.0, 0.0), 0.3);
  EXPECT_GT(at(*after, 5.0, 0.0), 0.7);
}

TEST_F(IntensityCalibrationTest, theNoiseGrowsWithTheOneOfTheLaser)
{
  auto constant = [](double, double, double r) {return 10000.0 * curve(r);};
  makeScans(120, 0.10, constant);
  const auto r = intensity_calibration::calibrate(scans_, *grid(enabled()), enabled());
  ASSERT_TRUE(r.success) << r.error;
  // one material: 10 % of noise, over the width between the limits
  const double expected = 100.0 * 0.10 * 10000.0 * curve(1.0) /
    (r.config.maxIntensity - r.config.minIntensity);
  EXPECT_NEAR(r.sigma / expected, 1.0, 0.15);
}

TEST_F(IntensityCalibrationTest, keepsTheConfigurationIfItCanNot)
{
  karto::IntensityGridConfig config = enabled();
  config.minIntensity = 100.0;
  config.maxIntensity = 900.0;
  config.rangePoints = {1.0, 10.0};
  config.rangeGains = {1.0, 0.5};

  // too few scans
  makeScans(2, 0.05, [](double x, double y, double r) {return material(x, y) * curve(r);});
  auto r = intensity_calibration::calibrate(scans_, *grid(config), config);
  EXPECT_FALSE(r.success);
  EXPECT_FALSE(r.error.empty());
  EXPECT_DOUBLE_EQ(r.config.minIntensity, 100.0);
  EXPECT_EQ(r.config.rangeGains, config.rangeGains);
}

TEST_F(IntensityCalibrationTest, rejectsALaserWithoutIntensities)
{
  makeScans(60, 0.0, [](double, double, double) {return 0.0;});
  EXPECT_FALSE(intensity_calibration::calibrate(scans_, *grid(enabled()), enabled()).success);
}

TEST_F(IntensityCalibrationTest, rejectsAConstantIntensity)
{
  makeScans(60, 0.0, [](double, double, double) {return 47.0;});
  const auto r = intensity_calibration::calibrate(scans_, *grid(enabled()), enabled());
  EXPECT_FALSE(r.success);
  EXPECT_DOUBLE_EQ(r.config.maxIntensity, 255.0);
}

TEST(IntensityCalibrationYaml, writesTheBlock)
{
  karto::IntensityGridConfig config;
  config.minIntensity = 7300.0;
  config.maxIntensity = 27400.5;
  EXPECT_EQ(
    intensity_calibration::toYaml(config, 0.0, 0.0),
    "intensity_calibration:\n  min_intensity: 7300\n  max_intensity: 27400.5\n"
    "  range_points: []\n  range_gains: []\n");
  config.rangePoints = {1.0, 2.5};
  config.rangeGains = {1.0, 0.75};
  EXPECT_EQ(
    intensity_calibration::toYaml(config, 15.8, 8.0),
    "intensity_calibration:\n  min_intensity: 7300\n  max_intensity: 27400.5\n"
    "  sigma: 15.8\n  range_points: [1, 2.5]\n  range_gains: [1, 0.75]\n"
    "  reliable_range: 8\n");
}

int main(int argc, char ** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
