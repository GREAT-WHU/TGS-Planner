#!/usr/bin/env python3
"""Exercise both ROS 2 nodes on the map from examples/synthetic_stairs."""

import argparse
import json
import os
from pathlib import Path
import secrets
import signal
import subprocess
import time
import unittest

import numpy as np
import rclpy
from geometry_msgs.msg import PointStamped, PoseStamped, PoseWithCovarianceStamped, TransformStamped
from nav_msgs.msg import Odometry, Path as Route
from rclpy.qos import DurabilityPolicy, QoSProfile
from sensor_msgs.msg import PointCloud2, PointField
from std_msgs.msg import Empty, String
from tf2_ros import StaticTransformBroadcaster
from visualization_msgs.msg import Marker, MarkerArray


START = (0.6, 0.0, 0.0)
GOAL = (6.8, 0.0, 1.6)
BODY = (0.6, 0.0, 0.48)
POINTS = '/tgs_test/points'
ODOM = '/tgs_test/odom'


def set_xyz(point, xyz):
    point.x, point.y, point.z = xyz


def xyz(route):
    return np.array([(p.pose.position.x, p.pose.position.y, p.pose.position.z)
                     for p in route.poses])


def scan(points, padding=0):
    rows = np.asarray(points, dtype='<f4').reshape(2, -1, 3)
    msg = PointCloud2(height=2, width=rows.shape[1], point_step=12, is_dense=True)
    msg.row_step = msg.width * msg.point_step + padding
    msg.fields = [PointField(name=k, offset=i * 4, datatype=PointField.FLOAT32, count=1)
                  for i, k in enumerate('xyz')]
    msg.data = b''.join(row.tobytes() + bytes(padding) for row in rows)
    return msg


def stop_launch(process):
    if process.poll() is None:
        os.killpg(process.pid, signal.SIGINT)
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGTERM)
            process.wait(timeout=5)


class Navigation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The launch file uses global names, including /goal and /initialpose.
        # Never publish synthetic inputs in the caller's active robot domain.
        original = int(os.getenv('ROS_DOMAIN_ID', '0'))
        os.environ['ROS_DOMAIN_ID'] = str(secrets.choice([i for i in range(1, 100) if i != original]))
        os.environ.pop('ROS_DISCOVERY_SERVER', None)
        os.environ.pop('ROS_STATIC_PEERS', None)
        if os.getenv('ROS_DISTRO') == 'humble':
            os.environ['ROS_LOCALHOST_ONLY'] = '1'
        else:
            os.environ.pop('ROS_LOCALHOST_ONLY', None)
            os.environ['ROS_AUTOMATIC_DISCOVERY_RANGE'] = 'LOCALHOST'
        rclpy.init(args=[])
        cls.addClassCleanup(rclpy.shutdown)
        cls.node = rclpy.create_node('tgs_test_' + str(os.getpid()))
        cls.addClassCleanup(cls.node.destroy_node)
        time.sleep(1)
        if cls.node.get_node_names() != [cls.node.get_name()]:
            raise RuntimeError('Test domain already in use. Run again to pick another domain.')

        cls.received = {}
        outputs = []
        latched = QoSProfile(depth=1, durability=DurabilityPolicy.TRANSIENT_LOCAL)
        for name, msg_type in [('path', Route), ('body_path', Route), ('path_marker', Marker),
                               ('status', String), ('reference', Route), ('cloud', PointCloud2),
                               ('fusion_diagnostics', String)]:
            qos = latched if name in ('path', 'body_path', 'path_marker', 'status') else 10
            outputs.append('/tgs/' + name)
            cls.node.create_subscription(msg_type, '/tgs/' + name,
                                         lambda msg, k=name: cls.received.update({k: msg}), qos)
        cls.publishers = {
            name: cls.node.create_publisher(msg_type, name, 5)
            for name, msg_type in [('/initialpose', PoseWithCovarianceStamped),
                                   ('/clicked_point', PointStamped), ('/goal_pose', PoseStamped),
                                   ('/goal', PoseStamped), ('/tgs/clear', Empty),
                                   (ODOM, Odometry), (POINTS, PointCloud2)]
        }
        cls.launch = subprocess.Popen([
            'ros2', 'launch', 'tgs_planner_ros2', 'tgs_ros2.launch.py',
            'surface_map_file:=' + str(cls.map_file), 'use_rviz:=false', 'enable_fusion:=true',
            'cloud_topic:=' + POINTS, 'odom_topic:=' + ODOM,
        ], start_new_session=True)
        cls.addClassCleanup(stop_launch, cls.launch)
        cls.wait(lambda: 'status' in cls.received and
                 all(cls.node.count_publishers(topic) for topic in outputs) and
                 all(p.get_subscription_count() for p in cls.publishers.values()) and
                 cls.node.count_subscribers('/tgs/path') >= 2, 'discovery', timeout=25)
        if json.loads(cls.received['status'].data)['state'] != 'ready':
            raise RuntimeError(cls.received['status'].data)
        # Complete a round trip through the planner and fusion subscriptions
        # before sending any best-effort odometry or scans.
        cls.publishers['/tgs/clear'].publish(Empty())
        cls.wait(lambda: 'reference' in cls.received, 'fusion startup')

    @classmethod
    def wait(cls, condition, label, timeout=6):
        deadline = time.monotonic() + timeout
        while not condition():
            if cls.launch.poll() is not None or time.monotonic() >= deadline:
                raise AssertionError(f'Waiting for {label}, last status {cls.received.get("status")}')
            rclpy.spin_once(cls.node, timeout_sec=0.02)

    def spin(self, seconds):
        end = time.monotonic() + seconds
        self.wait(lambda: time.monotonic() >= end, 'callbacks')

    def send(self, topic, msg, state=None, frame='map'):
        if hasattr(msg, 'header'):
            msg.header.frame_id = frame
            msg.header.stamp = self.node.get_clock().now().to_msg()
        if state:
            self.received.pop('status', None)
        self.publishers[topic].publish(msg)
        if state:
            self.wait(lambda: 'status' in self.received, topic)
            self.assertEqual(json.loads(self.received['status'].data)['state'], state)

    def setUp(self):
        self.received.clear()
        self.send('/tgs/clear', Empty(), 'ready')
        self.wait(lambda: all(k in self.received and not self.received[k].poses
                              for k in ('path', 'body_path', 'reference')), 'reset')
        odom = Odometry(child_frame_id='base_link')
        odom.pose.pose.orientation.w = 1.0
        set_xyz(odom.pose.pose.position, BODY)
        # Sensor subscribers have best-effort QoS. Feed odometry as a stream.
        for _ in range(3):
            self.send(ODOM, odom)
            self.spin(0.05)
        x, y = np.meshgrid(np.arange(0.4, 1.96, 0.05), np.arange(-0.8, 0.81, 0.05))
        floor = np.c_[x.ravel(), y.ravel(), np.zeros(x.size)]
        box = [(a, b, 0.115) for a in np.arange(1.35, 1.61, 0.04)
               for b in np.arange(-0.17, 0.18, 0.04)]
        self.floor_size = len(floor)
        self.points = np.vstack([floor, box]).astype('<f4')
        self.points = self.points[:len(self.points) // 2 * 2]

    def goal(self, position=GOAL, topic='/goal', state='planned'):
        msg = PoseStamped()
        set_xyz(msg.pose.position, position)
        msg.pose.orientation.w = 1.0
        self.send(topic, msg, state)

    def plan(self):
        for point, state in [(START, 'waiting_for_goal'), (GOAL, 'planned')]:
            msg = PointStamped()
            set_xyz(msg.point, point)
            self.send('/clicked_point', msg, state)
        self.wait(lambda: all(self.received.get(k) and self.received[k].poses
                              for k in ('path', 'body_path')) and
                  self.received.get('path_marker') and self.received['path_marker'].action == Marker.ADD,
                  'stairs route')
        self.spin(0.1)

    def fuse(self, msg, frame='map'):
        self.received.pop('fusion_diagnostics', None)
        self.send(POINTS, msg, frame=frame)
        self.wait(lambda: 'fusion_diagnostics' in self.received and
                  all(k in self.received and self.received[k].header.stamp == msg.header.stamp
                      for k in ('cloud', 'reference')), 'fused scan and reference')
        cloud = self.received['cloud']
        self.assertEqual(cloud.header.frame_id, 'map')
        self.assertEqual([f.name for f in cloud.fields], ['x', 'y', 'z', 'support', 'low_obstacle'])
        self.assertGreater(len(self.received['reference'].poses), 1)
        return np.frombuffer(cloud.data, dtype='<f4').reshape(-1, 5)

    def test_surface_markers(self):
        messages = []
        qos = QoSProfile(depth=1, durability=DurabilityPolicy.TRANSIENT_LOCAL)
        sub = self.node.create_subscription(MarkerArray, '/tgs/surface_markers', messages.append, qos)
        self.addCleanup(self.node.destroy_subscription, sub)
        self.wait(lambda: messages, 'surface markers')
        msg = messages[0]
        markers = {m.ns: m for m in msg.markers}
        self.assertNotIn('tgs_contours', markers)
        mesh = markers['tgs_traversable']
        self.assertEqual(mesh.type, Marker.TRIANGLE_LIST)
        self.assertGreater(np.ptp([p.z for p in mesh.points]), 1.0)
        self.assertEqual(len(mesh.colors), len(mesh.points))
        self.assertTrue(all(c == mesh.color for c in mesh.colors))
        color = mesh.color
        np.testing.assert_allclose([color.r, color.g, color.b, color.a],
                                   [41 / 255, 173 / 255, 151 / 255, 1.0])

    def test_stairs_and_fusion(self):
        self.plan()
        surface = xyz(self.received['path'])
        np.testing.assert_allclose(surface[[0, -1]], [START, GOAL], atol=0.04)
        np.testing.assert_allclose(xyz(self.received['body_path']), surface + [0, 0, 0.48], atol=1e-6)
        for _ in range(4):
            fused = self.fuse(scan(self.points))
        self.assertGreater(fused[:self.floor_size, 3].mean(), 0.85)
        self.assertGreater(fused[self.floor_size:, 4].sum(), 0)

    def test_padding(self):
        self.plan()
        fused = self.fuse(scan(self.points, padding=12))
        np.testing.assert_array_equal(fused[:, :3], self.points)

    def test_invalid_layout(self):
        self.plan()
        bad_stride, truncated, bad_field = [scan(self.points) for _ in range(3)]
        bad_stride.row_step -= 1
        truncated.data.pop()
        bad_field.fields[2].offset = bad_field.point_step - 1
        for msg in (bad_stride, truncated, bad_field):
            self.send(POINTS, msg)
        self.spin(0.4)
        self.assertNotIn('cloud', self.received)
        self.fuse(scan(self.points))

    def check_invalidation(self, action):
        self.plan()
        self.fuse(scan(self.points))
        marker = self.received['path_marker']
        self.received.clear()
        action()
        self.wait(lambda: all(k in self.received for k in
                              ('path', 'body_path', 'path_marker', 'reference')), 'path invalidation')
        for name in ('path', 'body_path', 'reference'):
            self.assertFalse(self.received[name].poses, name)
        cleared = self.received['path_marker']
        self.assertEqual((cleared.ns, cleared.id, cleared.action), (marker.ns, marker.id, Marker.DELETE))
        self.received.clear()
        self.send(POINTS, scan(self.points))
        self.spin(0.4)
        for name in ('cloud', 'reference', 'fusion_diagnostics'):
            self.assertNotIn(name, self.received)
        self.plan()
        self.fuse(scan(self.points))

    def test_clear(self):
        self.check_invalidation(lambda: self.send('/tgs/clear', Empty(), 'ready'))

    def test_unreachable_goal(self):
        self.check_invalidation(lambda: self.goal((300.0, 300.0, 1.6), state='no_path'))

    def test_off_map_start_rejected(self):
        msg = PoseWithCovarianceStamped()
        msg.pose.pose.orientation.w = 1.0
        msg.pose.pose.position.x = 300.0
        msg.pose.pose.position.z = 4.0
        self.send('/initialpose', msg, 'error')

    def test_initial_pose_frame_and_2d_goal(self):
        msg = PoseWithCovarianceStamped()
        msg.pose.pose.orientation.w = 1.0
        set_xyz(msg.pose.pose.position, START)
        self.send('/initialpose', msg, frame='unrelated')
        self.spin(0.2)
        self.assertEqual(json.loads(self.received['status'].data)['state'], 'ready')
        self.goal(state='error')
        self.send('/initialpose', msg, 'waiting_for_goal')
        self.goal((6.8, 0.0, 0.0), '/goal_pose')
        self.wait(lambda: self.received['path'].poses, 'upper landing')
        self.assertAlmostEqual(xyz(self.received['path'])[-1, 2], GOAL[2], delta=0.04)

    def test_lidar_transform(self):
        self.plan()
        tf = TransformStamped(child_frame_id='test_lidar')
        tf.header.frame_id = 'map'
        tf.header.stamp = self.node.get_clock().now().to_msg()
        offset = (0.78, 0.0, 0.48)
        set_xyz(tf.transform.translation, offset)
        tf.transform.rotation.w = 1.0
        broadcaster = StaticTransformBroadcaster(self.node)
        broadcaster.sendTransform(tf)
        self.spin(0.5)
        fused = self.fuse(scan(self.points - offset), frame='test_lidar')
        np.testing.assert_allclose(fused[:, :3], self.points, atol=1e-5)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stairs_map', type=Path, help='Path to the synthetic stairs.tgs')
    Navigation.map_file = parser.parse_args().stairs_map.resolve(strict=True)
    unittest.main(argv=[__file__], verbosity=2)
