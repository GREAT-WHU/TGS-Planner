"""Synthetic counterexamples for the engineering mapping profile. No ROS required."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np

binary = Path(sys.argv[1]).resolve()
config = Path(__file__).resolve().parents[4] / 'config/tgs_mapping_quadruped.yaml'


def cloud(path, xyz):
    n = len(xyz)
    header = ('VERSION .7\nFIELDS x y z\nSIZE 4 4 4\nTYPE F F F\nCOUNT 1 1 1\n'
              f'WIDTH {n}\nHEIGHT 1\nVIEWPOINT 0 0 0 1 0 0 0\nPOINTS {n}\nDATA ascii')
    np.savetxt(path, xyz, header=header, comments='', fmt='%.6f')


def build(folder, name, xyz, xs, heights, obstacles=None, profile=config):
    dst = folder / name
    cloud(folder/'input.pcd', xyz)
    zero = xs*0.
    poses = np.column_stack((np.arange(len(xs)), xs, zero, heights+.396, zero, zero, zero, zero+1.))
    np.savetxt(folder/'poses.txt', poses)
    args = [binary, '--config', profile, '--trajectory', folder/'poses.txt',
            '--pcd', folder/'input.pcd', '--output', dst]
    if obstacles is not None:
        cloud(folder/'obs.pcd', obstacles)
        args += ['--obstacles', folder/'obs.pcd']
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
    result = json.loads((dst/'RUN_RESULT.json').read_text())
    cells = np.load(dst/'map/evidence_cells.npy')
    return result, cells, np.load(dst/'map/evidence_links.npy')


def find(data, name):
    if isinstance(data, dict):
        if name in data:
            yield data[name]
        for value in data.values():
            yield from find(value, name)


with tempfile.TemporaryDirectory(prefix='tgs-guards-') as scratch:
    folder = Path(scratch)
    y = np.arange(-1.36, 1.37, .04)
    for name, gap, dz in [('up', .36, .74), ('down', .49, -.80)]:
        # Two measured floors separated by air. Sparse poses cannot prove stairs.
        xyz = [[side*(gap/2+x), b, dz if side>0 else 0.] for side in (-1, 1)
               for x in np.arange(0, 2.21, .04) for b in y]
        xs = np.r_[-gap/2-np.arange(4,-1,-1)*.48, gap/2+np.arange(5)*.48]
        result, cells, links = build(folder, name, xyz, xs, dz*(xs>0))
        assert not any(find(result, 'stair_bridged_intervals'))
        west = cells[:,0] < 0
        assert west.any() and (~west).any()
        assert not np.any(west[links[:,0]] != west[links[:,1]]), 'Unmeasured cliff joined'

    # No floor exists in the gap. Increasing the sampling rate on the
    # plateaus or adding two narrow off-centre shelves must not create one.
    for profile in (config, config.with_name("tgs_mapping_online_bag.yaml")):
        disabled = folder / profile.name
        disabled.write_text(profile.read_text().replace(
            "trajectory_keyframe_spacing: 0.45", "trajectory_keyframe_spacing: 0.0"))
        for name, edge, dz, step, shelf, cfg in [
                ("dense", .28, .85, .08, False, profile),
                ("down_dense", .245, -.80, .12, False, profile),
                ("side", .28, .85, .48, True, profile),
                ("unfiltered", .245, .80, .08, False, disabled)]:
            xyz = [(s*(edge+i*.04), b, dz if s>0 else 0.) for s in (-1, 1)
                   for i in range(56) for b in np.arange(68)*.04-1.35]
            if shelf:
                xyz += [(x+dx, .4+dy, z) for x,z in [(-edge*.45,dz*.34),(edge*.45,dz*.66)]
                        for dx in np.linspace(-.06,.06,5) for dy in np.linspace(-.04,.04,5)]
            n = round(1.92/step)+1
            xs = np.r_[np.linspace(-edge-1.92,-edge,n), np.linspace(edge,edge+1.92,n)]
            report, cells, links = build(folder, profile.stem+name, xyz, xs, dz*(xs>0), profile=cfg)
            if name in ("dense", "down_dense"):
                assert report["trajectory_conditioning"]["protected_source_intervals"] == [n-1]
            west = cells[:,0] < 0
            assert west.any() and (~west).any()
            assert not np.any(west[links[:,0]] != west[links[:,1]]), (name, profile)

    floor = [[x,b,0.] for x in np.arange(-2.6,2.61,.04) for b in y]
    xs = np.arange(-2.4,2.41,.20)
    rail = [[x,b,z] for x in np.arange(-.28,.281,.04) for b in (.331,.349)
            for z in np.arange(.04,.371,.04)]
    result, cells, _ = build(folder, 'wall', floor+rail, xs, xs*0., rail)
    assert sum(find(result, 'structured_near_path_assignments')) > 0
    assert (cells[:,3] > 0).any(), 'A real near-body wall was erased'
    duplicates = [[x,b,.31] for x,b,_ in rail]
    result, _, _ = build(folder, 'repeat', floor+duplicates, xs, xs*0., duplicates)
    assert sum(find(result, 'structured_near_path_assignments')) == 0

    # Stationary crouch-to-stand / stand-to-crouch at trajectory ends must be trimmed
    # on verified flat ground without disturbing moving walks or abrupt jumps.
    walk_x = np.linspace(0.0, 4.0, 12)
    walk_z = np.full_like(walk_x, 0.396)
    flat_cloud = [[x, b, 0.0] for x in np.arange(-1.0, 5.01, 0.05) for b in np.arange(-1.0, 1.01, 0.05)]
    crouch_rise = np.array([0.14, 0.145, 0.21, 0.28, 0.34, 0.396])
    # Positive: both ends crouch/stand 25.6 cm
    xs_both = np.r_[np.zeros(len(crouch_rise) - 1), walk_x, np.full(len(crouch_rise) - 1, walk_x[-1])]
    zs_both = np.r_[crouch_rise[:-1], walk_z, crouch_rise[:-1][::-1]] - 0.396
    res_both, cells_both, _ = build(folder, 'posture_both', flat_cloud, xs_both, zs_both)
    pf = res_both['stationary_posture_filter']
    assert pf['applied'] is True and pf['trimmed_start'] == len(crouch_rise) - 1 and pf['trimmed_end'] == len(crouch_rise) - 1, pf
    assert float(np.max(np.abs(cells_both[:, 2]))) < 0.02, 'Flat floor shifted by stationary crouch'
    # Negative 1: horizontal motion during rise (real ramp/stair start) must NOT be trimmed
    xs_move = np.r_[np.linspace(-0.65, 0.0, len(crouch_rise))[:-1], walk_x]
    zs_move = np.r_[crouch_rise[:-1], walk_z] - 0.396
    res_move, _, _ = build(folder, 'posture_move', flat_cloud, xs_move, zs_move)
    assert res_move['stationary_posture_filter']['applied'] is False, res_move['stationary_posture_filter']
    # Negative 2: abrupt single-step vertical jump must NOT be trimmed
    xs_jump = np.r_[np.zeros(5), walk_x]
    zs_jump = np.r_[np.full(5, 0.14), walk_z] - 0.396
    res_jump, _, _ = build(folder, 'posture_jump', flat_cloud, xs_jump, zs_jump)
    assert res_jump['stationary_posture_filter']['applied'] is False, res_jump['stationary_posture_filter']
    # Negative 3: uneven floor beneath anchor must NOT be trimmed
    uneven_cloud = [[x, b, 0.08 if x > 0.0 else 0.0] for x, b, _ in flat_cloud]
    res_uneven, _, _ = build(folder, 'posture_uneven', uneven_cloud, xs_both[:len(crouch_rise) - 1 + len(walk_x)], zs_both[:len(crouch_rise) - 1 + len(walk_x)])
    assert res_uneven['stationary_posture_filter']['applied'] is False, res_uneven['stationary_posture_filter']


