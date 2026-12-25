// Copyright (c) 2026 Angel Soriano
// Licensed under the GNU Lesser General Public License, version 2.1 (LGPL-2.1)
//
// Tests of the intensity layer of karto::OccupancyGrid and of the serialization of
// scan intensities.

#include <gtest/gtest.h>

#include <cmath>
#include <sstream>
#include <vector>

#include "karto_sdk/Karto.h"

namespace
{

constexpr int kBeams = 181;
constexpr double kResolution = 0.05;

karto::LaserRangeFinder * makeLaser(const std::string & name)
{
  karto::LaserRangeFinder * laser = karto::LaserRangeFinder::CreateLaserRangeFinder(
    karto::LaserRangeFinder_Custom, karto::Name(name));
  laser->SetMinimumRange(0.1);
  laser->SetMaximumRange(20.0);
  laser->SetRangeThreshold(12.0);
  laser->SetMinimumAngle(-M_PI_2);
  laser->SetMaximumAngle(M_PI_2);
  laser->SetAngularResolution(M_PI / (kBeams - 1));
  karto::SensorManager::GetInstance()->RegisterSensor(laser);
  return laser;
}

// Scan from the origin, facing +x, of a wall at x = 2 m. Beams hitting the wall with
// |y| < 0.3 m return `reflector` intensity, the rest `wall`.
karto::LocalizedRangeScan * makeScan(
  const std::string & name, double wall, double reflector, bool with_intensities = true)
{
  karto::RangeReadingsVector ranges(kBeams);
  karto::IntensityReadingsVector intensities(kBeams);
  for (int i = 0; i < kBeams; i++) {
    const double angle = -M_PI_2 + i * M_PI / (kBeams - 1);
    const double c = std::cos(angle);
    if (c < 0.2) {
      ranges[i] = 25.0;  // no return (beyond max range)
      intensities[i] = 0.0;
      continue;
    }
    ranges[i] = 2.0 / c;
    const double y = ranges[i] * std::sin(angle);
    intensities[i] = std::fabs(y) < 0.3 ? reflector : wall;
  }
  karto::LocalizedRangeScan * scan = with_intensities ?
    new karto::LocalizedRangeScan(karto::Name(name), ranges, intensities) :
    new karto::LocalizedRangeScan(karto::Name(name), ranges);
  scan->SetOdometricPose(karto::Pose2(0.0, 0.0, 0.0));
  scan->SetCorrectedPose(karto::Pose2(0.0, 0.0, 0.0));
  return scan;
}

double intensityAt(const karto::OccupancyGrid * grid, double x, double y)
{
  karto::Vector2<kt_int32s> cell = grid->WorldToGrid(karto::Vector2<kt_double>(x, y));
  return grid->GetCellIntensity(grid->GridIndex(cell, false));
}

class IntensityGridTest : public ::testing::Test
{
protected:
  void SetUp() override
  {
    laser_name_ = "laser_" + std::to_string(counter_++);
    makeLaser(laser_name_);
  }
  void TearDown() override
  {
    for (auto * s : scans_) {
      delete s;
    }
  }
  std::string laser_name_;
  karto::LocalizedRangeScanVector scans_;
  static int counter_;
};
int IntensityGridTest::counter_ = 0;

}  // namespace

TEST_F(IntensityGridTest, scanStoresAlignedIntensities)
{
  karto::LocalizedRangeScan * scan = makeScan(laser_name_, 10.0, 200.0);
  scans_.push_back(scan);
  ASSERT_TRUE(scan->HasIntensityReadings());
  ASSERT_NE(scan->GetIntensityReadings(), nullptr);
  EXPECT_FLOAT_EQ(scan->GetIntensityReadings()[kBeams / 2], 200.0f);

  // misaligned intensities are dropped
  scan->SetIntensityReadings(karto::IntensityReadingsVector(3, 1.0));
  EXPECT_FALSE(scan->HasIntensityReadings());
  EXPECT_EQ(scan->GetIntensityReadings(), nullptr);
}

TEST_F(IntensityGridTest, meanStrategyNormalizesOccupiedCells)
{
  scans_.push_back(makeScan(laser_name_, 20.0, 200.0));
  scans_.push_back(makeScan(laser_name_, 40.0, 240.0));

  karto::IntensityGridConfig config;
  config.enabled = true;
  config.minIntensity = 0.0;
  config.maxIntensity = 250.0;
  std::unique_ptr<karto::OccupancyGrid> grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  ASSERT_TRUE(grid);
  ASSERT_TRUE(grid->HasIntensity());

  // reflector: mean(200, 240) / 250 = 0.88; wall: mean(20, 40) / 250 = 0.12
  EXPECT_NEAR(intensityAt(grid.get(), 2.0, 0.0), 0.88, 1e-3);
  EXPECT_NEAR(intensityAt(grid.get(), 2.0, 1.0), 0.12, 1e-3);
  // free space has no intensity
  EXPECT_LT(intensityAt(grid.get(), 1.0, 0.0), 0.0);
}

TEST_F(IntensityGridTest, rangeCorrection)
{
  scans_.push_back(makeScan(laser_name_, 50.0, 200.0));
  karto::IntensityGridConfig config;
  config.enabled = true;
  config.maxIntensity = 1000.0;
  config.rangePoints = {1.0, 3.0};
  config.rangeGains = {1.0, 0.5};
  EXPECT_NEAR(config.GetRangeGain(2.0), 0.75, 1e-9);
  EXPECT_NEAR(config.GetRangeGain(0.5), 1.0, 1e-9);
  EXPECT_NEAR(config.GetRangeGain(9.0), 0.5, 1e-9);
  std::unique_ptr<karto::OccupancyGrid> grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  // the reflector is 2 m away: 200 / 0.75 / 1000
  EXPECT_NEAR(intensityAt(grid.get(), 2.0, 0.0), 0.2667, 2e-3);
  config.rangeGains = {1.0};
  EXPECT_FALSE(config.IsRangeTableValid());
}

TEST_F(IntensityGridTest, strategiesAndClamping)
{
  scans_.push_back(makeScan(laser_name_, 20.0, 300.0));  // 300 clamped to max
  scans_.push_back(makeScan(laser_name_, 60.0, 100.0));

  karto::IntensityGridConfig config;
  config.enabled = true;
  config.maxIntensity = 200.0;

  config.strategy = karto::IntensityStrategy_Max;
  std::unique_ptr<karto::OccupancyGrid> max_grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  EXPECT_NEAR(intensityAt(max_grid.get(), 2.0, 0.0), 1.0, 1e-3);
  EXPECT_NEAR(intensityAt(max_grid.get(), 2.0, 1.0), 0.3, 1e-3);

  config.strategy = karto::IntensityStrategy_Latest;
  std::unique_ptr<karto::OccupancyGrid> latest_grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  EXPECT_NEAR(intensityAt(latest_grid.get(), 2.0, 0.0), 0.5, 1e-3);
  EXPECT_NEAR(intensityAt(latest_grid.get(), 2.0, 1.0), 0.3, 1e-3);
}

TEST_F(IntensityGridTest, minCountAndDisabledLayer)
{
  scans_.push_back(makeScan(laser_name_, 20.0, 200.0));

  karto::IntensityGridConfig config;
  config.enabled = true;
  config.minCount = 5;  // a single scan gives 1 reading per cell
  std::unique_ptr<karto::OccupancyGrid> grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  EXPECT_LT(intensityAt(grid.get(), 2.0, 0.0), 0.0);

  std::unique_ptr<karto::OccupancyGrid> plain(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1));
  EXPECT_FALSE(plain->HasIntensity());
  EXPECT_LT(intensityAt(plain.get(), 2.0, 0.0), 0.0);
}

TEST_F(IntensityGridTest, theDarkestCellsAreKnown)
{
  for (int i = 0; i < 7; i++) {
    scans_.push_back(makeScan(laser_name_, 20.0, 200.0));
  }
  karto::IntensityGridConfig config;
  config.enabled = true;
  config.maxIntensity = 27370.231;
  // limits that are not exact in the single precision of the grid
  for (const double limit : {7455.2508, 7471.6592, 1021.8301, 443.17, 533.99991}) {
    config.minIntensity = limit;
    std::unique_ptr<karto::OccupancyGrid> grid(
      karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
    EXPECT_GE(intensityAt(grid.get(), 2.0, 0.0), 0.0) << limit;
    EXPECT_NEAR(intensityAt(grid.get(), 2.0, 0.0), 0.0, 1e-6) << limit;
  }
}

TEST_F(IntensityGridTest, scansWithoutIntensitiesAreIgnored)
{
  scans_.push_back(makeScan(laser_name_, 20.0, 200.0, false));
  karto::IntensityGridConfig config;
  config.enabled = true;
  std::unique_ptr<karto::OccupancyGrid> grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  ASSERT_TRUE(grid);
  EXPECT_LT(intensityAt(grid.get(), 2.0, 0.0), 0.0);
  EXPECT_EQ(grid->GetValue(grid->WorldToGrid(karto::Vector2<kt_double>(2.0, 0.0))),
    karto::GridStates_Occupied);
}

TEST_F(IntensityGridTest, cloneKeepsIntensityLayer)
{
  scans_.push_back(makeScan(laser_name_, 20.0, 200.0));
  karto::IntensityGridConfig config;
  config.enabled = true;
  std::unique_ptr<karto::OccupancyGrid> grid(
    karto::OccupancyGrid::CreateFromScans(scans_, kResolution, 0, 0.1, config));
  std::unique_ptr<karto::OccupancyGrid> clone(grid->Clone());
  EXPECT_NEAR(intensityAt(clone.get(), 2.0, 0.0), intensityAt(grid.get(), 2.0, 0.0), 1e-9);
}

TEST_F(IntensityGridTest, intensitiesSurviveSerialization)
{
  karto::LocalizedRangeScan * scan = makeScan(laser_name_, 20.0, 200.0);
  karto::LocalizedRangeScan * plain = makeScan(laser_name_, 20.0, 200.0, false);
  scans_.push_back(scan);
  scans_.push_back(plain);

  std::stringstream buffer;
  {
    boost::archive::binary_oarchive oa(buffer);
    const karto::LaserRangeScan * a = scan;
    const karto::LaserRangeScan * b = plain;
    oa << a << b;
  }
  karto::LaserRangeScan * loaded = nullptr;
  karto::LaserRangeScan * loaded_plain = nullptr;
  {
    boost::archive::binary_iarchive ia(buffer);
    ia >> loaded >> loaded_plain;
  }
  ASSERT_NE(loaded, nullptr);
  ASSERT_TRUE(loaded->HasIntensityReadings());
  for (int i = 0; i < kBeams; i++) {
    EXPECT_FLOAT_EQ(loaded->GetIntensityReadings()[i], scan->GetIntensityReadings()[i]);
  }
  ASSERT_NE(loaded_plain, nullptr);
  EXPECT_FALSE(loaded_plain->HasIntensityReadings());
  delete loaded;
  delete loaded_plain;
}

int main(int argc, char ** argv)
{
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
