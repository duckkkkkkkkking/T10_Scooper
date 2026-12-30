"""Validate the actual grouped OBJ in metres against the solid STL in mm."""
import numpy as np
from pathlib import Path
from verify import require, generic, load_stl

base = Path(__file__).resolve().parents[1]
xyz = []
groups = {}
for line in (base / 'geometry/T10_V5_air_m.obj').read_text().splitlines():
    if line.startswith('v '):
        xyz.append(list(map(float, line.split()[1:])))
    elif line.startswith('g '):
        name = line.split()[1]
        groups[name] = []
    elif line.startswith('f '):
        groups[name].append(list(map(int, line.split()[1:])))
require(set(groups) == {'inlet', 'outlet', 'wall'}, 'tag set')
pts = np.array(xyz) * 1000
mesh = {k: pts[np.array(v)-1] for k, v in groups.items()}
results = generic(np.concatenate(list(mesh.values())))
require(results['euler'] == 2, 'invalid fluid topology')
for name, z, area in [('inlet', 0, -9199.93364), ('outlet', 85.5, 580)]:
    tri = mesh[name]
    require(np.allclose(tri[:, :, 2], z), 'wrong plane '+name)
    a, b, c = tri.transpose(1, 0, 2)
    signed = np.cross(b-a, c-a)[:, 2].sum()/2
    require(abs(signed-area) < 0.005, 'wrong cap area or normal '+name)
# Check triangle positions, reversed winding and triangulation of the wall.
plastic = load_stl(base / 'print/T10_V5.stl')
# Group by Z station for fast matching, allowing for float32 and metre rounding.
t = mesh['wall'][:, [0, 2, 1]]
by_z = {}
for tri in plastic:
    by_z.setdefault(round(float(tri[0, 2]), 4), []).append(tri)
matched = 0
for z, group in by_z.items():
    m = t[np.isclose(t[:, 0, 2], z, rtol=0, atol=0.0001)]
    if len(m) == 0:
        continue
    a = np.array(group).reshape(-1, 9)
    for b in m.reshape(-1, 9):
        require(np.min(np.max(np.abs(a-b), axis=1)) < 1e-5, f'wall mismatch near {z}')
        matched += 1
require(matched == len(t), 'unmatched wall triangles')
print('Air shell matches solid, mm³', results)
