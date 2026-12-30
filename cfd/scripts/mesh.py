"""Generate a single conforming, swept polyMesh with two separate relief paths."""
from pathlib import Path
import numpy as np
from geometry import cad, stations

POLY = Path('constant/polyMesh')


def header(name, kind='dictionary'):
    return 'FoamFile\n{\n version 2.0; format ascii; class '+kind+'; object '+name+';\n}\n'


def foamlist(name, kind, seq, fmt):
    with (POLY/name).open('w') as f:
        f.write(header(name,kind)+'%d\n(\n'%len(seq))
        np.savetxt(f,seq,fmt)
        f.write(')\n')


def zoning(ids):
    with (POLY/'cellZones').open('w') as f:
        f.write(header('cellZones','regIOobject')+'1\n(\nfins\n{\ntype cellZone;\ncellLabels List<label>\n%d\n(\n'%len(ids))
        np.savetxt(f, ids, '%d')
        f.write(');\n}\n)\n')


def generate(spec):
    t, report = cad(spec)
    name, level = spec['design'], spec['mesh']
    L = 85.5 if name=='E' else t[:,:,2].max()
    gap = float(spec['gap'])
    C = L + gap
    # nx, ny, axial factor, gap layers, cross-rim cells
    nx,ny,k,ng,b = dict(c=(12,20,1,3,3),m=(18,30,1.5,5,5),
                        f=(24,40,2,7,7),x=(32,52,2.6,9,9))[level]
    # Never round a specified physical gap to a whole duct cell.
    z = [-24.]
    def to(end,n):
        z.extend(np.linspace(z[-1],end,int(np.ceil(n*k))+1)[1:])
    to(-12,3)
    to(0,5)
    iz0 = len(z)-1
    to(4,3)
    iz4 = len(z)-1
    to(36,14)
    to(64,11)
    to(78.5,9)
    to(L,5)
    izL = len(z)-1
    if gap:
        z.extend(np.linspace(L,C,ng+1)[1:])
    izC = len(z)-1
    to(C+2,3)
    izP = len(z)-1
    to(C+12,5)
    to(C+142,22)
    izE = len(z)-1
    to(C+162,6)
    z = np.array(z)
    duct, exact = stations(t, z[iz0:izL+1], nx, ny, name)
    xy = duct[np.clip(np.arange(len(z))-iz0,0,izL-iz0)]
    # Base grid, extra cells outside the 10 x 58 exit and under the V4 plate.
    sata = name in ('V4','C','D','E') and not spec.get('sealed',False)
    strip = 2*b if sata else b
    nz = len(z)-1
    y0,y1,x0,x1 = b,b+ny,b,b+nx
    pts = np.zeros((nz+1,y1+strip+1,x1+b+1,3))
    pts[:,:,:,2] = z[:,None,None]
    pts[:,y0:y1+1,x0:x1+1,:2] = xy
    on = np.zeros(np.array(pts.shape[:3])-1,dtype=bool)
    on[:,y0:y1,x0:x1] = True
    # The stationary hub closes the first 12 mm of the annular approach.
    face_xy = (xy[0,1:,1:]+xy[0,:-1,1:]+xy[0,1:,:-1]+xy[0,:-1,:-1])/4
    on[z[:-1] < -12,y0:y1,x0:x1] = np.linalg.norm(face_xy,axis=2) >= 19
    if gap:
        sl = slice(izL,izC+1)
        # Perimeter slit through the actual 2 mm rim, including its four corners.
        gx,gy = xy[-1,0,:,0],xy[-1,:,0,1]
        def extend(x):
            return np.r_[x[0]-np.arange(b,0,-1)*2/b,x,x[-1]+np.arange(1,b+1)*2/b]
        pts[sl,:y1+b+1,:,0] = extend(gx)[None,None,:]
        pts[sl,:y1+b+1,:,1] = extend(gy)[None,:,None]
        on[izL:izC,:y1+b,:] = True
    if sata:
        # Aperture below y=45: replace the circular segment by an equal-area slot.
        rim = xy[0,-1]
        i = np.flatnonzero(np.isclose(rim[:,1],41.8,atol=.002)&(abs(rim[:,0])<=34.9))
        lo,hi = i[0]+b,i[-1]+b
        width = np.ptp(rim[i,0])
        area = 56**2*np.arccos(45/56)-45*np.sqrt(56**2-45**2)
        bottom = np.r_[np.linspace(41.8,45,b+1)[1:],np.linspace(45,45+area/width,b+1)[1:]]
        pts[:iz4+1,y1+1:,lo:hi+1,0] = rim[i,0][None,None,:]
        pts[:iz4+1,y1+1:,lo:hi+1,1] = bottom[None,:,None]
        on[:iz0,y1:,lo:hi] = True
        on[iz0:iz4,y1+b:,lo:hi] = True
        report.update(sata_width_mm=width,sata_area_mm2=area)
    ijk = np.column_stack(np.nonzero(on))
    iz,iy,ix = ijk.T
    n = len(iz)
    indices = np.full(on.shape,-1)
    indices[on] = np.arange(n)
    # Node order winds counterclockwise looking upstream.
    vid = np.arange(np.prod(pts.shape[:3])).reshape(pts.shape[:3])
    hexa = np.column_stack([vid[iz+dz,iy+dy,ix+dx] for dz in (0,1)
                            for dx,dy in ((0,0),(1,0),(1,1),(0,1))])
    keep, fids = np.unique(hexa,return_inverse=True)
    points = pts.reshape(-1,3)[keep]
    hexa = fids.reshape(n,8)
    cell_pts = points[hexa]
    centers = cell_pts.mean(1)
    # Positive face area normal to z. Store the mapping for conservative section probes.
    corners = cell_pts[:,:4,:2]
    ca = corners[:,2]-corners[:,0]
    cb = corners[:,3]-corners[:,1]
    area0 = (ca[:,0]*cb[:,1]-ca[:,1]*cb[:,0])/2
    assert area0.min()>0, ('bad cell bottom', area0.min(),ijk[area0.argmin()])
    core = (ix>=x0)&(ix<x1)&(iy>=y0)&(iy<y1)
    a = np.bincount(iz,area0*core,minlength=nz)
    report.update(nCells=n, min_base_mm2=area0.min(), mouth_mm2=a[iz0],
                  exact_mm2=exact[0],max_area_err_pct=100*np.max(abs(a[iz0:izL+1]/exact-1)))
    # Internal faces sorted upper triangular by owner, neighbour.
    surrounded = np.pad(indices,1,constant_values=-1)
    intern, bounds = [], {}
    for axis, loop in enumerate([[4,5,6,7],[3,7,6,2],[1,2,6,5]]):
        for sign in [1,-1]:
            idx = ijk+1
            idx[:,axis] += sign
            nbr = surrounded[tuple(idx.T)]
            if sign==1:
                m = np.flatnonzero(nbr>=0)
                intern.append(np.column_stack([m,nbr[m],hexa[m][:,loop],np.full(len(m),axis)]))
            j = np.flatnonzero(nbr<0)
            patch = np.full(len(j),'wall',dtype='U12')
            if axis==0:
                patch[(iz[j]==0)&(sign==-1)]='fan'
                patch[(iz[j]==nz-1)&(sign==1)]='exhaust'
                patch[(iz[j]==iz4-1)&(sign==1)&(~core[j])]='sata'
            else:
                patch[(iz[j]>=izL)&(iz[j]<izC)]='gap'
                patch[(iz[j]>=izP)&(iz[j]<izE)]='finSide'
            for p in np.unique(patch):
                m = j[patch==p]
                bounds.setdefault(str(p),[]).append(np.column_stack([m,hexa[m][:,loop if sign==1 else [[0,3,2,1],[0,1,5,4],[0,4,7,3]][axis]]]))
    internal = np.vstack(intern)
    internal = internal[np.lexsort((internal[:,1],internal[:,0]))]
    allfaces = [internal[:,2:6]]
    owners = [internal[:,0]]
    start, patches = len(internal), {}
    POLY.mkdir(parents=True,exist_ok=True)
    with (POLY/'boundary').open('w') as f:
        f.write(header('boundary','polyBoundaryMesh')+'%d\n(\n'%len(bounds))
        for patch, parts in bounds.items():
            group = np.vstack(parts)
            owners.append(group[:,0])
            allfaces.append(group[:,1:])
            typ = 'wall' if patch=='wall' else 'patch'
            f.write('%s\n{ type %s; nFaces %d; startFace %d; }\n'%(patch,typ,len(group),start))
            patches[patch]=[start,len(group)]
            start += len(group)
        f.write(')\n')
    foamlist('points','vectorField',points*.001,'(%.12g %.12g %.12g)')
    foamlist('faces','faceList',np.vstack(allfaces),'4(%d %d %d %d)')
    foamlist('owner','labelList',np.concatenate(owners),'%d')
    foamlist('neighbour','labelList',internal[:,1],'%d')
    zone = np.flatnonzero((iz>=izP)&(iz<izE))
    zoning(zone)
    axial = np.flatnonzero(internal[:,-1]==0)
    np.savez('grid.npz',idx=ijk,core=core,xyz=centers,z=z,area=area0,axial=axial,
             conn=internal[axial,:2],stations=[iz0,izL,izC,izP,izE],shape=[nx,ny],
             walls=np.vstack(bounds['wall'])[:,0],base=cell_pts[:,:4,:2])
    report['fan_area_mm2']=area0[iz==0].sum()
    print('Mesh', report, patches, flush=True)
    return report,patches
