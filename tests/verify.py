#!/usr/bin/env python3
"""Check closed binary STL solids in millimetres. Requires only Python 3 and NumPy.

python verify.py part.stl [more.stl ...]          # geometry only
python verify.py --v5 --json duct.stl             # also check the V5 interfaces
Coordinates for --v5: +X toward CPU, +Y toward motherboard, +Z toward GPU.
"""
import argparse
import json
import struct
from pathlib import Path
import numpy as np


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_stl(path):
    """Use the on-disk float32 coordinates, not the optional stored normals."""
    raw = path.read_bytes()
    require(len(raw) >= 84, 'truncated STL header')
    count = struct.unpack_from('<I', raw, 80)[0]
    require(count and len(raw) == 84 + 50 * count, 'expected nonempty binary STL')
    dtype = [('normal', '<3f4'), ('points', '<9f4'), ('attr', '<u2')]
    points = np.frombuffer(raw, dtype=dtype, offset=84)['points']
    require(np.isfinite(points).all(), 'non-finite vertex')
    return points.astype(np.float64).reshape(-1, 3, 3)


def topology(ids, nv):
    """Require paired oriented edges, one cycle per vertex and one shell."""
    edges = ids.ravel() * nv + np.roll(ids, -1, axis=1).ravel()
    rev = (edges % nv) * nv + edges // nv
    order = np.argsort(edges)
    require(np.all(np.diff(edges[order])), 'repeated oriented edge')
    twin = order[np.argsort(np.argsort(rev))]
    require(np.array_equal(edges[twin], rev), 'unpaired edge')
    # Traversing a twin and then the next side turns around one vertex.
    turn = twin // 3 * 3 + (twin + 1) % 3
    labels = np.arange(len(turn))
    for _ in range(len(turn).bit_length()):
        labels = np.minimum(labels, labels[turn])
        turn = turn[turn]
    require(len(np.unique(labels)) == nv, 'non-manifold vertex fan')
    adjacent = (twin // 3).reshape(-1, 3).tolist()
    seen = {0}
    todo = [0]
    while todo:
        for j in adjacent[todo.pop()]:
            if j not in seen:
                seen.add(j)
                todo.append(j)
    require(len(seen) == len(ids), 'disconnected shells')
    return nv - len(edges) // 2 + len(ids)


def candidate_pairs(t):
    """Balanced bounding-box hierarchy. Walk node pairs in batches."""
    n = len(t)
    width = 1 << (n - 1).bit_length()
    centres = t.mean(axis=1)
    order = np.arange(width) % n
    size = width
    while size > 1:
        groups = order.reshape(-1, size)
        c = centres[groups]
        axes = np.ptp(c, axis=1).argmax(axis=1)
        keys = np.take_along_axis(c, axes[:, None, None], axis=2)[:, :, 0]
        order = np.take_along_axis(groups, keys.argsort(axis=1), axis=1).ravel()
        size //= 2
    # Drop duplicate padding leaves and build parent boxes bottom up.
    low, high = t.min(axis=1)[order], t.max(axis=1)[order]
    _, keep = np.unique(order, return_index=True)
    discard = np.ones(width, bool)
    discard[keep] = False
    low[discard], high[discard] = np.inf, -np.inf
    levels = [(low, high)]
    while len(low) > 1:
        low = np.minimum(low[::2], low[1::2])
        high = np.maximum(high[::2], high[1::2])
        levels.append((low, high))

    def descend(level, i, j):
        lo, hi = levels[level]
        a = (2 * i[:, None] + [0, 0, 1, 1]).ravel()
        b = (2 * j[:, None] + [0, 1, 0, 1]).ravel()
        hit = a <= b if level else a < b
        for k in range(3):
            hit &= (lo[a, k] <= hi[b, k]) & (lo[b, k] <= hi[a, k])
        a, b = a[hit], b[hit]
        for start in range(0, len(a), 16384):
            u, v = a[start:start + 16384], b[start:start + 16384]
            if level:
                yield from descend(level - 1, u, v)
            else:
                yield order[u], order[v]

    yield from descend(len(levels) - 2, np.array([0]), np.array([0]))


def check_intersections(t, ids):
    """Separating-axis test for pairs with no shared vertex. Touching counts."""
    for i, j in candidate_pairs(t):
        test = ~(ids[i, :, None] == ids[j, None, :]).any(axis=(1, 2))
        i, j = i[test], j[test]
        if not len(i):
            continue
        a, b = t[i] - t[i, :1], t[j] - t[i, :1]
        u, v = np.roll(a, -1, axis=1) - a, np.roll(b, -1, axis=1) - b
        na = np.cross(u[:, 0], u[:, 1])
        nb = np.cross(v[:, 0], v[:, 1])

        def axes():
            yield na
            yield nb
            for k in range(3):
                for m in range(3):
                    yield np.cross(u[:, k], v[:, m])
            # In-plane axes matter for coplanar triangles.
            for k in range(3):
                yield np.cross(na, u[:, k])
                yield np.cross(nb, v[:, k])

        possible = np.ones(len(i), bool)
        for axis in axes():
            p = np.einsum('ijk,ik->ij', a, axis)
            q = np.einsum('ijk,ik->ij', b, axis)
            eps = 1e-9 * np.abs(axis).sum(axis=1)
            possible &= (p.max(1) + eps >= q.min(1)) & (q.max(1) + eps >= p.min(1))
            if not possible.any():
                break
        if possible.any():
            r = np.flatnonzero(possible)[0]
            raise ValueError(f'non-neighbour contact between faces {i[r]} and {j[r]}')


def generic(t):
    points, ids = np.unique(t.reshape(-1, 3), axis=0, return_inverse=True)
    ids = ids.reshape(-1, 3).astype(np.int64)
    a, b, c = t.transpose(1, 0, 2)
    normals = np.cross(b - a, c - a)
    lengths = np.linalg.norm(normals, axis=1)
    require(np.min(lengths) > 0, 'degenerate triangle')
    euler = topology(ids, len(points))
    volume = np.einsum('ij,ij->', a - points.mean(0), normals) / 6
    require(volume > 0, 'non-positive signed volume')
    check_intersections(t, ids)
    # Exclude triangles on the lowest plane. Overhang is measured from vertical.
    above = t[:, :, 2].max(axis=1) > points[:, 2].min() + 1e-6
    angles = np.arctan2(-normals[:, 2], np.linalg.norm(normals[:, :2], axis=1))
    return dict(triangles=len(t), vertices=len(points), euler=euler, components=1,
                volume_mm3=round(float(volume), 3), max_overhang_deg=round(
                float(np.degrees(angles[above].max())), 3), intersections=0)


def vertical_extreme(t, boundaries, direction):
    """Clip faces to X/Z half-spaces before taking a Y maximum or minimum."""
    inside = np.ones(t.shape[:2], bool)
    candidate = np.ones(len(t), bool)
    for axis, value, sign in boundaries:
        mask = sign * (t[:, :, axis] - value) >= 0
        candidate &= mask.any(axis=1)
        inside &= mask
    heights = direction * t[:, :, 1]
    best = heights[inside].max(initial=-np.inf)
    for tri in t[candidate & (heights.max(axis=1) > best)]:
        polygon = list(tri)
        for axis, value, sign in boundaries:
            if not polygon:
                break
            out = []
            for a, b in zip(polygon, polygon[1:] + polygon[:1]):
                da, db = sign * (a[axis] - value), sign * (b[axis] - value)
                if da >= 0:
                    out.append(a)
                if da * db < 0:
                    out.append(a + (b - a) * (da / (da - db)))
            polygon = out
        for p in polygon:
            best = max(best, direction * p[1])
    require(np.isfinite(best), 'empty clearance region')
    return float(direction * best)


def screw_bore(t, x, y):
    """Check circular rim at the fan plane and unobstructed axial passage."""
    xy = t[:, :, :2] - [x, y]
    bed = np.unique(xy[np.abs(t[:, :, 2]) < 1e-5], axis=0)
    rim = bed[np.abs(np.linalg.norm(bed, axis=1) - 2.3) < 0.01]
    require(len(rim) >= 20, f'missing nominal 4.6 mm rim at ({x}, {y})')
    angles = np.sort(np.arctan2(rim[:, 1], rim[:, 0]))
    require(np.diff(np.r_[angles, angles[0] + 2*np.pi]).max() < 0.33,
            f'incomplete screw rim at ({x}, {y})')
    a = xy
    b = np.roll(a, -1, axis=1)
    side = a[:, :, 0] * b[:, :, 1] - a[:, :, 1] * b[:, :, 0]
    require(not ((side > 0).all(1) | (side < 0).all(1)).any(), 'covered screw axis')
    d = b - a
    s = -(a * d).sum(2) / np.maximum((d * d).sum(2), 1e-24)
    nearest = a + np.clip(s, 0, 1)[:, :, None] * d
    return float(2 * np.linalg.norm(nearest, axis=2).min())


def v5(t):
    points = t.reshape(-1, 3)
    z = points[:, 2]
    require(abs(z.min()) < 1e-4 and abs(z.max() - 85.5) < 1e-4, 'V5 Z limits')
    end = points[z > z.max() - 1e-4, :2]
    extent = np.r_[end.min(axis=0), end.max(axis=0)]
    require(np.allclose(extent, [-18, -13, -4, 49], atol=1e-4), 'V5 outlet limits')
    bores = [screw_bore(t, x, -52.5) for x in (-52.5, 52.5)]
    require(min(bores) >= 4.54, f'obstructed screw bore {min(bores):.3f}')
    roof = vertical_extreme(t, [(0, -19, 1), (0, 5, -1), (2, 36, 1)], -1)
    floor = vertical_extreme(t, [(2, 1.80001, 1), (2, 50, -1)], 1)
    # Distance to XY bounding boxes of every triangle rising past the 4 mm
    # screw seats is a conservative lower bound on axial tool clearance.
    beyond = t[t[:, :, 2].max(axis=1) > 4.00001, :, :2]
    tool = []
    for x in (-52.5, 52.5):
        axis = np.array([x, -52.5])
        closest = np.clip(axis, beyond.min(1), beyond.max(1))
        tool.append(float(np.linalg.norm(closest-axis, axis=1).min()))
    require(min(tool) >= 6, 'obstructed 12 mm diameter tool envelope')
    plug_gap, sata_gap = 16 + roof, 55 - floor
    require(plug_gap >= 3 - 1e-4, f'8-pin gap {plug_gap:.4f} mm < 3')
    require(sata_gap >= 10 - 1e-4, f'SATA gap {sata_gap:.4f} mm < 10')
    return dict(length_mm=85.5, outlet_xy_limits=extent.round(4).tolist(),
                bore_min_diameters_mm=[round(d, 4) for d in bores],
                tool_radius_lower_bound_mm=round(min(tool), 3),
                power_vertical_mm=round(plug_gap, 4), sata_vertical_mm=round(sata_gap, 4))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--v5', action='store_true', help='check V5 duct interfaces')
    parser.add_argument('--json', action='store_true', help='emit a JSON array')
    parser.add_argument('paths', nargs='+', type=Path)
    args = parser.parse_args()
    rows = []
    for path in args.paths:
        row = dict(file=str(path))
        try:
            t = load_stl(path)
            row.update(generic(t))
            if args.v5:
                row.update(v5(t))
            row['ok'] = True
        except (OSError, ValueError) as error:
            row.update(ok=False, error=str(error))
        rows.append(row)
        if not args.json:
            print('PASS' if row['ok'] else 'FAIL', path, ' '.join(
                f'{k}={v}' for k, v in row.items() if k not in ('file', 'ok')))
    if args.json:
        print(json.dumps(rows, ensure_ascii=False, indent=2))
    return int(not all(row['ok'] for row in rows))


if __name__ == '__main__':
    raise SystemExit(main())
