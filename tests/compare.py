#!/usr/bin/env python3
"""Compare axial air passages in the released binary STL files, in mm.

python tests/compare.py [--csv docs/sections.csv] [old.stl] [new.stl]
Sampling the geometric area does not predict pressure or flow rate.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

from verify import load_stl, require


ROOT = Path(__file__).resolve().parents[1]
STEP = 0.5


def passage(tri, z, final):
    """Follow signed XY loops of a Z slice, excluding the smaller screw holes."""
    # The caller provides crossing triangles only. At exact mesh stations,
    # take the slice from above, except at the outlet where we use below.
    lo = tri[:, :, 2] < z if final else tri[:, :, 2] <= z
    nxt = np.roll(tri, -1, axis=1)
    other = np.roll(lo, -1, axis=1)
    up, down = lo & ~other, ~lo & other

    def intersection(a, b):
        # Always interpolate from low to high so twins match bit for bit.
        w = (z - a[:, 2]) / (b[:, 2] - a[:, 2])
        return (1 - w[:, None]) * a[:, :2] + w[:, None] * b[:, :2]

    start = intersection(nxt[down], tri[down])
    end = intersection(tri[up], nxt[up])
    edges = {}
    for a, b in zip(map(tuple, start), map(tuple, end)):
        if a != b:
            require(a not in edges, f'branch at z={z}')
            edges[a] = b
    holes = []
    while edges:
        origin, p = edges.popitem()
        points = [origin]
        while p != origin:
            require(p in edges, f'open contour at z={z}')
            points.append(p)
            p = edges.pop(p)
        xy = np.asarray(points)
        x, y = xy.T
        # With outward STL winding, holes run clockwise, hence this sign.
        area = 0.5 * (y @ np.roll(x, -1) - x @ np.roll(y, -1))
        if area > 0:
            holes.append((area, xy))
    require(holes, f'missing air passage at z={z}')
    return max(holes, key=lambda item: item[0])


def sample(path):
    tri = load_stl(path)
    low, high = tri[:, :, 2].min(1), tri[:, :, 2].max(1)
    length = float(high.max())
    require(low.min() == 0 and length > 0, 'fan plane must be z=0')
    profile = {}
    for z in np.r_[np.arange(0, length, STEP), length]:
        last = z == length
        mask = (low < z) & (high >= z) if last else (low <= z) & (high > z)
        area, polygon = passage(tri[mask], z, last)
        profile[float(z)] = float(area)
    bounds = np.array([polygon.min(0), polygon.max(0)])
    values = np.array(list(profile.values()))
    growth = np.max(values - np.minimum.accumulate(values))
    print(f'{path.name}  length={length:g} mm  inlet={values[0]:.2f} mm²  '
          f'outlet={values[-1]:.2f} mm²  outlet center={bounds.mean(0).tolist()} mm  '
          f'largest rise after a minimum={growth:.5f} mm²  samples={len(profile)}')
    return length, bounds, profile, growth


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('old', type=Path, nargs='?',
                        default=ROOT / 'reference/T10_V4_duct_trial.stl')
    parser.add_argument('new', type=Path, nargs='?', default=ROOT / 'print/T10_V5.stl')
    parser.add_argument('--csv', type=Path, help='write full profile by Z coordinate')
    args = parser.parse_args()
    a, box_a, old, _ = sample(args.old)
    b, box_b, new, growth = sample(args.new)
    print(f'Inlet area change = {100 * (new[0] / old[0] - 1):+.2f}%')
    print('  z (mm)    V4 (mm²)    V5 (mm²)')
    for z in sorted({0, 4, 10, 20, 30, 36, 50, 60, 70, 80, a, b}):
        if z in new:
            old_area = f'{old[z]:.2f}' if z in old else '-'
            print(f'{z:8.1f}{old_area:>12s}{new[z]:12.2f}')
    if args.csv:
        with args.csv.open('w', newline='', encoding='utf-8') as file:
            out = csv.writer(file, lineterminator='\n')
            out.writerow(['z_mm', 'V4_area_mm2', 'V5_area_mm2'])
            for z in sorted(old.keys() | new.keys()):
                out.writerow([z, *(f'{p[z]:.5f}' if z in p else '' for p in (old, new))])
    require(abs(b - a - 1) < 1e-4, 'expected 1 mm extension')
    require(np.allclose(box_a, box_b, rtol=0, atol=1e-4), 'outlet bounds changed')
    require(abs(old[a] - new[b]) < 1e-3, 'outlet areas differ')
    require(new[0] > old[0], 'inlet did not open up')
    require(growth < 1e-3, 'V5 area grows downstream at sampled stations')


if __name__ == '__main__':
    main()
