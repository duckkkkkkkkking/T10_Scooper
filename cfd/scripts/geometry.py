"""All sections are taken from oriented triangles, in the original mm axes."""
import json, os, subprocess
from pathlib import Path
import numpy as np
from compare import passage
from verify import load_stl, generic, v5, require

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'reference/T10_V4_duct_trial.stl'
NEW = ROOT / 'print/T10_V5.stl'


def slice_at(t, z):
    low, high = t[:, :, 2].min(1), t[:, :, 2].max(1)
    last = z == high.max()
    mask = (low < z) & (high >= z) if last else (low <= z) & (high > z)
    return passage(t[mask], z, last)


def extract_v4():
    """Use the exact wall connectivity, including the kink at z=36."""
    t = load_stl(OLD)
    end = t[:, :, 2].max()
    inside = t[np.ptp(t[:, :, 2], axis=1) > 0]
    pts, tri = np.unique(inside.reshape(-1, 3), axis=0, return_inverse=True)
    tri = tri.reshape(-1, 3)
    lookup = {tuple(p): i for i, p in enumerate(pts)}
    cap, group = [], []
    for z, tag in [(0, 'inlet'), (end, 'outlet')]:
        _, ring = slice_at(t, z)
        ids = [lookup[x, y, z] for x, y in ring]
        if not z:
            seed = ids[0]
        pts = np.vstack([pts, [*ring.mean(0), z]])
        if z:
            ids.reverse()
        for i, j in zip(ids, ids[1:] + ids[:1]):
            cap.append([len(pts)-1, i, j])
            group.append(tag)
    labels = {seed}
    while True:
        hit = np.isin(tri, list(labels)).any(1)
        found = set(tri[hit].ravel())
        if found == labels:
            break
        labels = found
    faces = np.vstack([cap, tri[hit, ::-1]])
    used, index = np.unique(faces, return_inverse=True)
    pts, faces = pts[used], index.reshape(-1, 3)
    checks = generic(pts[faces])
    require(checks['euler'] == 2, 'bad V4 cavity')
    print('V4 exact wall triangles', hit.sum(), checks)
    rows = ['# T10 V4 | m | original STL inner triangles reversed, capped']
    rows.extend('v %.12g %.12g %.12g' % tuple(p/1000) for p in pts)
    last = ''
    for face, g in zip(faces, group + ['wall'] * int(hit.sum())):
        if last != g:
            rows.append('g '+g)
            last = g
        rows.append('f %d %d %d' % tuple(face+1))
    (ROOT/'geometry/T10_V4_air_m.obj').write_text('\n'.join(rows)+'\n')


def cad(spec):
    name = spec['design']
    if name not in ('V4','B','C','D','E','V5') and 'params' not in spec:
        raise ValueError('Provide explicit parameters for '+name)
    path = OLD if name in ('V4', 'B', 'C', 'D', 'E') else NEW
    info = {}
    if 'params' in spec:
        path = Path('shape.stl')
        subprocess.run(['node', ROOT/'optimization/geometry/build.js',
                        json.dumps(spec['params']), 'shape'], check=True)
        t = load_stl(path)
        info.update(generic(t))
        info.update(v5(t))
        require(info['max_overhang_deg'] <= 59, 'overhang')
        require(abs(slice_at(t, 85.5)[0]-580) < .001, 'outlet')
    else:
        t = load_stl(path)
    a,b,c = t.transpose(1,0,2)
    info['material_cm3'] = float(np.einsum('ij,ij->', a, np.cross(b-a,c-a))/6000)
    if name in ('B','C','D','E'):
        # Ablations are virtual changes to the fluid path only.
        info['material_cm3'] = None
    return t, info


def face_grid(t, z, u, v):
    """Intersect rays with the actual piecewise linear polygon on each station."""
    area, xy = slice_at(t, z)
    extent = np.ptp(xy, axis=0)/2
    mid = xy.min(0)+extent
    p = (xy-mid)/extent
    order = np.argsort(np.arctan2(p[:,1],p[:,0]))
    p = p[order]
    theta = np.arctan2(p[:,1],p[:,0])
    x,y = np.meshgrid(u,v)
    vec = np.stack([x,y],axis=-1)
    r = np.max(abs(vec),axis=-1)
    k = np.searchsorted(theta, np.arctan2(y,x))
    a, b = p[k-1], p[k%len(p)]
    d = b-a
    def cross(a,b):
        return a[...,0]*b[...,1]-a[...,1]*b[...,0]
    scale = cross(a,b)/np.where(r==0,1,cross(vec,d))*r
    grid = mid + extent*vec*np.where(r==0,1,scale)[...,None]
    return grid, area


def stations(t, z, nx, ny, name):
    def coord(n, factor):
        u = np.linspace(-1,1,n+1)
        return u + factor*u*(1-u*u)
    u,v = coord(nx,.23),coord(ny,.18)
    layers, exact = [], []
    alt = load_stl(NEW) if name in ('C','D') else None
    for s in z:
        g, area = face_grid(t, min(s,t[:,:,2].max()), u,v)
        if name == 'C':
            # Enlarge the roof only, retaining V4 floor and port.
            h = face_grid(alt,0,u,v)[0]-face_grid(t,0,u,v)[0]
            g += h * np.clip(-v[:,None,None]*2,0,1)*max(0,1-s/18)**2
        layers.append(g)
        exact.append(area)
    grids = np.array(layers)
    if name == 'D':
        # Smooth the V4 axial path locally without changing either opening.
        from scipy.ndimage import gaussian_filter1d
        dz = .5
        zz = np.arange(0,z[-1]+dz,dz)
        dense = np.array([face_grid(t,s,u,v)[0] for s in zz])
        smooth = gaussian_filter1d(dense,4/dz,axis=0,mode='nearest')
        from scipy.interpolate import interp1d
        delta = interp1d(zz,smooth-dense,axis=0)(z)
        grids += delta * np.clip(np.minimum(z-1,z[-1]-z)/5,0,1)[:,None,None,None]
    # Harmonic smoothing of interior nodes, with fixed CAD perimeter and grading.
    for _ in range(nx//2):
        g = grids
        def mix(a,axis):
            d = np.diff(a)
            w = (d[:-1]/(d[1:]+d[:-1])).reshape((1,-1,1,1) if axis==1 else (1,1,-1,1))
            q = g[:,:,1:-1] if axis==1 else g[:,1:-1]
            i = np.arange(len(a)-2)
            return (1-w)*q.take(i,axis=axis)+w*q.take(i+2,axis=axis)
        g[:,1:-1,1:-1] = .5*(mix(u,2)+mix(v,1))
    return grids, np.array(exact)


if __name__ == '__main__':
    extract_v4()
