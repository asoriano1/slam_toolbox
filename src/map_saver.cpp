/*
 * map_saver
 * Copyright (c) 2019, Samsung Research America
 *
 * THE WORK (AS DEFINED BELOW) IS PROVIDED UNDER THE TERMS OF THIS CREATIVE
 * COMMONS PUBLIC LICENSE ("CCPL" OR "LICENSE"). THE WORK IS PROTECTED BY
 * COPYRIGHT AND/OR OTHER APPLICABLE LAW. ANY USE OF THE WORK OTHER THAN AS
 * AUTHORIZED UNDER THIS LICENSE OR COPYRIGHT LAW IS PROHIBITED.
 *
 * BY EXERCISING ANY RIGHTS TO THE WORK PROVIDED HERE, YOU ACCEPT AND AGREE TO
 * BE BOUND BY THE TERMS OF THIS LICENSE. THE LICENSOR GRANTS YOU THE RIGHTS
 * CONTAINED HERE IN CONSIDERATION OF YOUR ACCEPTANCE OF SUCH TERMS AND
 * CONDITIONS.
 *
 */

/* Author: Steven Macenski */

#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <regex>
#include "slam_toolbox/map_saver.hpp"

namespace map_saver
{

/*****************************************************************************/
template<class NodeT>
MapSaver::MapSaver(
  NodeT node, const std::string & map_name,
  const std::string & intensity_map_name,
  std::function<std::string()> prepare_intensity_map)
: logger_(node->get_logger()), namespace_str_(node->get_namespace()),
  map_name_(map_name), intensity_map_name_(intensity_map_name),
  prepare_intensity_map_(std::move(prepare_intensity_map)), received_map_(false)
/*****************************************************************************/
{
  server_ = node->template create_service<slam_toolbox::srv::SaveMap>(
    "slam_toolbox/save_map",
    std::bind(
      &MapSaver::saveMapCallback, this, std::placeholders::_1,
      std::placeholders::_2, std::placeholders::_3));

  auto mapCallback =
    [this](const nav_msgs::msg::OccupancyGrid::SharedPtr msg) -> void
    {
      received_map_ = true;
    };

  sub_ = node->template create_subscription<nav_msgs::msg::OccupancyGrid>(
    map_name_, rclcpp::QoS(1), mapCallback);
}

/*****************************************************************************/
bool MapSaver::saveMapCallback(
  const std::shared_ptr<rmw_request_id_t> request_header,
  const std::shared_ptr<slam_toolbox::srv::SaveMap::Request> req,
  std::shared_ptr<slam_toolbox::srv::SaveMap::Response> response)
/*****************************************************************************/
{
  if (!received_map_) {
    RCLCPP_WARN(
      logger_,
      "Map Saver: Cannot save map, no map yet received on topic %s.",
      map_name_.c_str());
    response->result = response->RESULT_NO_MAP_RECEIEVD;
    return false;
  }

  const std::string name = req->name.data;

  // check if name is formmated file path
  static const std::regex allowed("^[A-Za-z0-9_./-]+$");
  if (!std::regex_match(name, allowed)) {
    RCLCPP_ERROR(logger_, "Invalid map file path: %s", name.c_str());
    response->result = response->RESULT_UNDEFINED_FAILURE;
    return false;
  }

  // Before saving anything: both maps are published again with the calibration
  std::string intensity_yaml;
  if (!intensity_map_name_.empty() && prepare_intensity_map_) {
    intensity_yaml = prepare_intensity_map_();
  }

  std::string set_namespace;
  if (!namespace_str_.empty()) {
    set_namespace = " -r __ns:=" + namespace_str_;
  }

  if (name != "") {
    RCLCPP_INFO(
      logger_,
      "SlamToolbox: Saving map as %s.", name.c_str());
    int rc = system(("ros2 run nav2_map_server map_saver_cli -f " + name  + " --ros-args -p map_subscribe_transient_local:=true -p save_map_timeout:=5.0" + set_namespace).c_str());
    if (rc == 0) {
      response->result = response->RESULT_SUCCESS;
    } else {
      response->result = response->RESULT_UNDEFINED_FAILURE;
    }
  } else {
    RCLCPP_INFO(
      logger_,
      "SlamToolbox: Saving map in current directory.");
    int rc = system(("ros2 run nav2_map_server map_saver_cli --ros-args -p map_subscribe_transient_local:=true -p save_map_timeout:=5.0" + set_namespace).c_str());
    if (rc == 0) {
      response->result = response->RESULT_SUCCESS;
    } else {
      response->result = response->RESULT_UNDEFINED_FAILURE;
    }
  }

  if (!intensity_map_name_.empty() && response->result == response->RESULT_SUCCESS) {
    // Raw mode keeps the [0, 100] intensity values (and -1 as unknown) through save/load.
    const std::string intensity_name = (name != "" ? name : std::string("map")) + "_intensity";
    RCLCPP_INFO(
      logger_,
      "SlamToolbox: Saving intensity map as %s.", intensity_name.c_str());
    int rc = system(
      ("ros2 run nav2_map_server map_saver_cli -f " + intensity_name + " -t " +
      intensity_map_name_ + " --mode raw --ros-args -p map_subscribe_transient_local:=true" +
      " -p save_map_timeout:=5.0" +
      set_namespace).c_str());
    if (rc != 0) {
      response->result = response->RESULT_UNDEFINED_FAILURE;
    } else if (!intensity_yaml.empty()) {
      // The map is only valid with its calibration: both go in the same file. The map
      // server ignores the keys it does not know.
      std::ofstream file(intensity_name + ".yaml", std::ios::app);
      file << "\n" << intensity_yaml;
      file.close();
      if (!file) {
        RCLCPP_ERROR(
          logger_, "SlamToolbox: Could not write the calibration to %s.yaml.",
          intensity_name.c_str());
        response->result = response->RESULT_UNDEFINED_FAILURE;
      }
    }
  }

  rclcpp::sleep_for(std::chrono::seconds(1));
  return true;
}

// explicit instantiation for the supported template types
template MapSaver::MapSaver(
  rclcpp::Node::SharedPtr, const std::string &, const std::string &,
  std::function<std::string()>);
template MapSaver::MapSaver(
  rclcpp_lifecycle::LifecycleNode::SharedPtr, const std::string &, const std::string &,
  std::function<std::string()>);

}  // namespace map_saver
