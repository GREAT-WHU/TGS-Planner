#!/usr/bin/env python3
"""Run the Noetic planner and fusion nodes on the public staircase example."""

import argparse
from collections import deque
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import time
import unittest
from xmlrpc.client import ServerProxy

import numpy as np
import rospy
from geometry_msgs.msg import PointStamped, PoseStamped, PoseWithCovarianceStamped
from nav_msgs.msg import Odometry, Path as Route
from sensor_msgs.msg import PointCloud2, PointField
from std_msgs.msg import Bool, Empty, String
from std_srvs.srv import Trigger
from visualization_msgs.msg import Marker, MarkerArray


START = (0.6, 0.0, 0.0)
GOAL = (6.8, 0.0, 1.6)
CANCEL = '/tgs_global_planner/cancel'


def scan(points, padding=0):
    rows = np.asarray(points, dtype='<f4').reshape(2, -1, 3)
    msg = PointCloud2(height=2, width=rows.shape[1], point_step=12, is_dense=True)
    msg.row_step = msg.width * msg.point_step + padding
    msg.fields = [PointField(k, i * 4, PointField.FLOAT32, 1) for i, k in enumerate('xyz')]
    msg.data = b''.join(row.tobytes() + bytes(padding) for row in rows)
    return msg


def stop_launch(process):
    if process.poll() is None:
        os.killpg(process.pid, signal.SIGINT)
        try:
            process.wait(timeout=15)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGTERM)
            process.wait(timeout=5)


class Navigation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Start a fresh local master even if the shell points at a robot.
        with socket.socket() as sock:
            sock.bind(('127.0.0.1', 0))
            port = str(sock.getsockname()[1])
        os.environ.pop('ROS_HOSTNAME', None)
        os.environ['ROS_IP'] = '127.0.0.1'
        uri = 'http://127.0.0.1:' + port
        os.environ['ROS_MASTER_URI'] = uri
        cls.launch = subprocess.Popen([
            'roslaunch', '-p', port, 'tgs_planner_ros', 'tgs_planner.launch',
            'surface_map_file:=' + str(cls.map_file), 'enable_fusion:=true',
        ], start_new_session=True)
        cls.addClassCleanup(stop_launch, cls.launch)

        def master_ready():
            try:
                with ServerProxy(uri) as master:
                    return master.getPid('/tgs_test')[0] == 1
            except OSError:
                return False

        cls.wait(master_ready, 'private ROS master', 20)
        rospy.init_node('tgs_navigation_test', anonymous=True, disable_signals=True)
        cls.addClassCleanup(rospy.signal_shutdown, 'tests complete')
        cls.messages = {}
        cls.subs = []
        for topic, msg_type in [('/tgs_global_planner/status', String), ('/tgs/path', Route),
                                ('/tgs/body_path', Route), ('/tgs/path_marker', Marker),
                                ('/tgs/cloud', PointCloud2), ('/tgs/reference', Route),
                                ('/tgs/terrain_direct', Bool), ('/tgs/body_pose', Odometry)]:
            history = deque(maxlen=32)
            cls.messages[topic.split('/')[-1]] = history
            cls.subs.append(rospy.Subscriber(topic, msg_type, history.append, queue_size=32))
        cls.pub = {
            topic: rospy.Publisher(topic, msg_type, queue_size=10)
            for topic, msg_type in [('/clicked_point', PointStamped), ('/goal', PoseStamped),
                                    ('/initialpose', PoseWithCovarianceStamped),
                                    ('/move_base_simple/goal', PoseStamped), ('/tgs/clear', Empty),
                                    ('/odom', Odometry), ('/points', PointCloud2)]
        }
        cls.wait(lambda: all(p.get_num_connections() for p in [*cls.pub.values(), *cls.subs])
                 and cls.messages['status'], 'node connections', 20)
        if json.loads(cls.messages['status'][-1].data)['state'] != 'ready':
            raise RuntimeError(cls.messages['status'][-1].data)
        rospy.wait_for_service(CANCEL, timeout=5)
        cls.cancel = rospy.ServiceProxy(CANCEL, Trigger, persistent=True)
        cls.addClassCleanup(cls.cancel.close)

    @classmethod
    def wait(cls, condition, label, timeout=5):
        deadline = time.monotonic() + timeout
        while not condition():
            if cls.launch.poll() is not None or time.monotonic() >= deadline:
                raise AssertionError('Timed out waiting for ' + label)
            time.sleep(0.01)

    def send(self, topic, msg, expected=None, frame='map'):
        if hasattr(msg, 'header'):
            msg.header.frame_id = frame
            msg.header.stamp = rospy.Time.now()
        if expected:
            self.messages['status'].clear()
        self.pub[topic].publish(msg)
        if expected:
            self.wait(lambda: self.messages['status'], topic)
            self.assertEqual(json.loads(self.messages['status'][-1].data)['state'], expected)

    def setUp(self):
        self.messages['path'].clear()
        self.send('/tgs/clear', Empty(), 'ready')
        self.wait(lambda: self.messages['path'] and not self.messages['path'][-1].poses, 'reset')
        odom = Odometry(child_frame_id='base_link')
        odom.pose.pose.orientation.w = 1.0
        odom.pose.pose.position.x, odom.pose.pose.position.z = 0.6, 0.48
        self.send('/odom', odom)
        self.wait(lambda: self.messages['body_pose'] and
                  self.messages['body_pose'][-1].header.stamp == odom.header.stamp, 'odometry')
        time.sleep(0.1)
        for history in self.messages.values():
            history.clear()
        # Space points further apart than the 6 cm output voxel size.
        self.points = np.array([(x, y, 0.0) for x in np.linspace(0.5, 1.9, 20)
                                for y in np.linspace(-0.8, 0.8, 20)], dtype='<f4')

    def plan(self):
        for point, state in [(START, 'waiting_for_goal'), (GOAL, 'planned')]:
            click = PointStamped()
            click.point.x, click.point.y, click.point.z = point
            self.send('/clicked_point', click, state)
        self.wait(lambda: self.messages['path_marker'] and
                  self.messages['path_marker'][-1].action == Marker.ADD and
                  all(self.messages[k] and self.messages[k][-1].poses for k in ('path', 'body_path')),
                  'valid route')
        time.sleep(0.1)

    def process(self, msg, expect_reference=True):
        self.send('/points', msg)
        for key in (['cloud', 'reference'] if expect_reference else ['cloud']):
            self.wait(lambda: self.messages[key] and
                      self.messages[key][-1].header.stamp == msg.header.stamp, key)
        if expect_reference:
            self.assertGreater(len(self.messages['reference'][-1].poses), 1)
        cloud = self.messages['cloud'][-1]
        self.assertEqual([f.name for f in cloud.fields], ['x', 'y', 'z', 'support', 'low_obstacle'])
        return np.frombuffer(cloud.data, dtype='<f4').reshape(-1, 5)

    def check_invalidation(self, mode):
        self.plan()
        marker = self.messages['path_marker'][-1]
        self.assertGreater(self.process(scan(self.points))[:, 3].sum(), 0)
        for history in self.messages.values():
            history.clear()
        if mode == 'busy':
            # Allow the single-slot queue to replace pending work during reset.
            burst = scan(np.tile(self.points, (200, 1)))
            for _ in range(3):
                self.send('/points', burst)
            time.sleep(0.02)
        if mode == 'cancel':
            self.assertTrue(self.cancel().success)
        elif mode == 'unreachable':
            goal = PoseStamped()
            goal.pose.position.x, goal.pose.position.y = 300.0, 300.0
            goal.pose.orientation.w = 1.0
            self.send('/goal', goal, 'no_path')
        else:
            self.send('/tgs/clear', Empty(), 'ready')
        self.wait(lambda: all(self.messages[k] and not self.messages[k][-1].poses
                              for k in ('path', 'body_path')), 'empty global paths')
        if mode == 'busy':
            self.wait(lambda: any(not p.poses for p in list(self.messages['reference'])),
                      'reset while processing a burst')
            for _ in range(3):
                self.send('/points', scan(self.points))
        time.sleep(0.2)
        msg = self.messages
        with self.subTest(event='delete line'):
            self.assertTrue(msg['path_marker'])
            removed = msg['path_marker'][-1]
            self.assertEqual((removed.ns, removed.id, removed.action), (marker.ns, marker.id, Marker.DELETE))
        with self.subTest(event='invalidate reference'):
            self.assertTrue(msg['reference'])
            self.assertFalse(msg['reference'][-1].poses)
            self.assertTrue(msg['terrain_direct'] and not msg['terrain_direct'][-1].data)
        # Noetic still forwards scans as obstacles when it has no route.
        result = self.process(scan(self.points), expect_reference=False)
        time.sleep(0.1)
        with self.subTest(event='no stale route'):
            refs = list(msg['reference'])
            empty = next((i for i, p in enumerate(refs) if not p.poses), -1)
            self.assertFalse(any(p.poses for p in refs[empty + 1:]))
            self.assertEqual(len(result), len(self.points))
            self.assertEqual(result[:, 3:].sum(), 0)
        self.plan()
        if mode == 'busy':
            for _ in range(3):
                self.send('/points', scan(self.points))
        restored = self.process(scan(self.points))
        self.assertGreater(restored[:, 3].sum(), 0)

    def test_surface_markers(self):
        msg = rospy.wait_for_message('/tgs/surface_markers', MarkerArray, timeout=5)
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

    def test_clear(self):
        self.check_invalidation('clear')

    def test_cancel(self):
        self.check_invalidation('cancel')

    def test_unreachable(self):
        self.check_invalidation('unreachable')

    def test_reset_during_scan_burst(self):
        self.check_invalidation('busy')

    def test_off_map_start_rejected(self):
        msg = PoseWithCovarianceStamped()
        msg.pose.pose.orientation.w = 1.0
        msg.pose.pose.position.x = 300.0
        msg.pose.pose.position.z = 4.0
        self.send('/initialpose', msg, 'error')

    def test_initial_pose_frame(self):
        start = PoseWithCovarianceStamped()
        start.pose.pose.position.x = START[0]
        start.pose.pose.orientation.w = 1.0
        self.send('/initialpose', start, frame='other')
        time.sleep(0.2)
        self.assertFalse(self.messages['status'])
        self.send('/initialpose', start, 'waiting_for_goal')
        goal = PoseStamped()
        goal.pose.position.x = GOAL[0]
        goal.pose.orientation.w = 1.0
        self.send('/move_base_simple/goal', goal, 'planned')
        self.wait(lambda: self.messages['path'] and self.messages['path'][-1].poses, '2D plan')
        self.assertAlmostEqual(self.messages['path'][-1].poses[-1].pose.position.z, GOAL[2], delta=0.04)

    def test_padded_rows(self):
        self.plan()
        out = self.process(scan(self.points, padding=12))
        # VoxelGrid changes the order of points.
        actual = out[np.lexsort((out[:, 1], out[:, 0])), :3]
        np.testing.assert_allclose(actual, self.points, atol=1e-6)

    def test_tag_filter_with_row_padding(self):
        self.plan()
        msg = scan(self.points)
        msg.fields.append(PointField('tag', 12, PointField.UINT8, 1))
        msg.point_step = 16
        msg.row_step = msg.width * msg.point_step + 8
        rows = np.zeros((2, msg.width, 4), dtype='<f4')
        rows[:, :, :3] = self.points.reshape(2, -1, 3)
        tags = rows.view('u1').reshape(2, -1, 16)[:, :, 12]
        tags[0, 0], tags[1, -1] = 0x10, 0x20
        msg.data = b''.join(row.tobytes() + bytes(8) for row in rows)
        out = self.process(msg)
        actual = out[np.lexsort((out[:, 1], out[:, 0])), :3]
        np.testing.assert_allclose(actual, self.points[1:-1], atol=1e-6)

    def test_bad_layout(self):
        self.plan()
        stride, truncated, field = [scan(self.points) for _ in range(3)]
        stride.row_step -= 1
        truncated.data = truncated.data[:-1]
        field.fields[2].offset = 9
        tag = scan(self.points)
        tag.fields.append(PointField('tag', 12, PointField.UINT8, 1))
        for bad in (stride, truncated, field, tag):
            self.send('/points', bad)
        time.sleep(0.2)
        self.assertFalse(self.messages['cloud'])
        self.process(scan(self.points))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stairs_map', type=Path)
    Navigation.map_file = parser.parse_args().stairs_map.resolve(strict=True)
    unittest.main(argv=[__file__], verbosity=2)
