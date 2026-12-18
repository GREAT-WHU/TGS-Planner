"""Offline import guards for ROS PointCloud2, time matching and downhill returns."""
import sys
import struct
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace as Item
from unittest.mock import patch
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[4]/'python'))
from tgs_py import slam_import as s


def message(t=0):
    row = lambda z: struct.pack('>fffxxxx', 1., 0., z)
    return Item(point_step=12, row_step=16, width=1, height=2, is_bigendian=True,
                header=Item(stamp=Item(sec=t, nanosec=0)), data=row(-1.)+row(.8),
                fields=[Item(name=k, datatype=7, offset=i*4, count=1) for i,k in enumerate('xyz')])


class Import(unittest.TestCase):
    def test_endian_stride_and_truncation(self):
        m = message()
        np.testing.assert_allclose(s._unpack_pc2(m)[:,2], [-1,.8])
        m.data = m.data[:-1]
        with self.assertRaises(ValueError):
            s._unpack_pc2(m)

    def test_interpolation_gap(self):
        poses = [s.TimedPose(t, np.zeros(3), np.array([0.,0.,0.,1.])) for t in [0.,.2]]
        result, _ = s.match_pose(poses, np.array([0.,.2]), .1, .03, True)
        self.assertIsNone(result)

    def test_downhill_and_obstacles(self):
        def stream(_, topics):
            for t in range(4):
                m = message(t)
                m.pose = Item(pose=Item(position=Item(x=t,y=0.,z=0.),
                                        orientation=Item(x=0.,y=0.,z=0.,w=1.)))
                yield topics[0],m
        with tempfile.TemporaryDirectory() as d, patch.object(s,'_iter_bag_messages',stream):
            kwargs = dict(preset='navigation_lio', support_view_height=.6, chunk_frames=2)
            result = s.export_from_bag('ignored',d,**kwargs)
            self.assertEqual(len(s.read_pcd_xyz(result['pcd'])),8)
            np.testing.assert_allclose(s.read_pcd_xyz(result['support_pcd'])[:,2], [-1]*4)
            with self.assertRaisesRegex(RuntimeError,'No ground support'):
                s.export_from_bag('ignored',d, support_view_depth=.6, **kwargs)

    def test_split_volume_order(self):
        with tempfile.TemporaryDirectory() as d:
            for i in [0,10,2]:
                (Path(d)/f'log_{i}.bag').touch()
            with patch.object(s,'_iter_bag_messages',side_effect=lambda p,_:[p.name]) as _read:
                names = list(_iterator(Path(d), []))
            self.assertEqual(names, ['log_0.bag','log_2.bag','log_10.bag'])


_iterator = s._iter_bag_messages
if __name__ == '__main__':
    unittest.main()

