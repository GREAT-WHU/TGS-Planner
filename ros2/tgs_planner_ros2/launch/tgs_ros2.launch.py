import os
from ament_index_python.packages import get_package_share_directory
from launch import LaunchDescription
from launch.actions import DeclareLaunchArgument
from launch.conditions import IfCondition
from launch.substitutions import LaunchConfiguration
from launch_ros.actions import Node


def generate_launch_description():
    pkg_share = get_package_share_directory("tgs_planner_ros2")
    default_cfg = os.path.join(pkg_share, "config", "tgs_planner_ros2.yaml")

    params_file = LaunchConfiguration("params_file")
    map_file = LaunchConfiguration("surface_map_file")
    map_frame = LaunchConfiguration("map_frame")
    robot_frame = LaunchConfiguration("robot_frame")
    robot_radius = LaunchConfiguration("robot_radius")
    base_height = LaunchConfiguration("base_height")
    enable_fusion = LaunchConfiguration("enable_fusion")
    cloud_topic = LaunchConfiguration("cloud_topic")
    odom_topic = LaunchConfiguration("odom_topic")
    rviz_config = LaunchConfiguration("rviz_config")
    use_rviz = LaunchConfiguration("use_rviz")

    return LaunchDescription([
        DeclareLaunchArgument("params_file", default_value=default_cfg),
        DeclareLaunchArgument("surface_map_file", default_value=""),
        DeclareLaunchArgument("map_frame", default_value="map"),
        DeclareLaunchArgument("robot_frame", default_value="base_link"),
        DeclareLaunchArgument("robot_radius", default_value="0.30"),
        DeclareLaunchArgument("base_height", default_value="0.48"),
        DeclareLaunchArgument("enable_fusion", default_value="true"),
        DeclareLaunchArgument("cloud_topic", default_value="/points"),
        DeclareLaunchArgument("odom_topic", default_value="/odom"),
        DeclareLaunchArgument("use_rviz", default_value="false"),
        DeclareLaunchArgument("rviz_config", default_value=""),

        Node(
            package="tgs_planner_ros2",
            executable="tgs_global_planner_node",
            name="tgs_global_planner",
            output="screen",
            parameters=[
                params_file,
                {
                    "map_file": map_file,
                    "map_frame": map_frame,
                    "robot_frame": robot_frame,
                    "robot_radius": robot_radius,
                    "base_height": base_height,
                },
            ],
        ),
        Node(
            condition=IfCondition(enable_fusion),
            package="tgs_planner_ros2",
            executable="tgs_online_fusion_node",
            name="tgs_online_fusion",
            output="screen",
            parameters=[
                params_file,
                {
                    "surface_map_file": map_file,
                    "map_frame": map_frame,
                    "robot_frame": robot_frame,
                    "base_height": base_height,
                    "cloud_topic": cloud_topic,
                    "odom_topic": odom_topic,
                },
            ],
        ),
        Node(
            condition=IfCondition(use_rviz),
            package="rviz2",
            executable="rviz2",
            name="rviz2",
            arguments=["-d", rviz_config],
            output="screen",
        ),
    ])
