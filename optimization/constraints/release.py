"""Build into a scratch directory, test exports, leave historical files alone."""
import json
import shutil
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from geometry import ROOT, slice_at
from verify import generic, v5, load_stl, require


def run(*args, cwd=ROOT):
    subprocess.run(args,cwd=cwd,check=True)


def release():
    params=(ROOT/'geometry/T10_V6_parameters.json').read_text()
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        run('node',ROOT/'optimization/geometry/build.js',params,'T10_V6','release',cwd=work)
        for folder in ('tests','geometry','web','print'):
            (work/folder).mkdir()
        for src,dst in [('T10_V6.html','web'),('T10_V6_air_m.obj','geometry'),('T10_V6.stl','print')]:
            (work/src).rename(work/dst/src)
        # Run the repository checks with only the input file names changed.
        for test in ['air.py','offline.js','verify.py']:
            code=(ROOT/'tests'/test).read_text().replace('T10_V5','T10_V6')
            (work/'tests'/test).write_text(code)
        run('node','-e',"""const fs=require('fs'),g=require('./src/shape'),
        p={...g.V5,...JSON.parse(process.argv[1])};
        fs.writeFileSync(process.argv[2],Buffer.from(g.stl(g.build(p,'base'))));""",
            params,work/'print/T10_V6_fit.stl')
        run('node','tests/offline.js',cwd=work)
        run('python','tests/air.py',cwd=work)
        v=load_stl(work/'print/T10_V6.stl')
        check=dict(**generic(v),**v5(v))
        require(check['max_overhang_deg']<=59,'overhang')
        area,out=slice_at(v,85.5)
        require(abs(area-580)<.001 and np.allclose(np.ptp(out,0),[10,58]),'port dimensions')
        require(np.allclose((out.max(0)+out.min(0))/2,[-11,18]),'port centre')
        print('V6',check)
        run('python','tests/compare.py','reference/T10_V4_duct_trial.stl',work/'print/T10_V6.stl')
        # Coordinate extrema vs the V5 envelope, without claiming full assembly clearance.
        old=load_stl(ROOT/'print/T10_V5.stl')
        def limits(t,z):
            a=t[(t[:,:,2].min(1)<=z)&(t[:,:,2].max(1)>z)]
            b=np.roll(a,-1,axis=1)
            use=(a[:,:,2]<=z)!=(b[:,:,2]<=z)
            a,b=a[use],b[use]
            p=a+(b-a)*((z-a[:,2])/(b[:,2]-a[:,2]))[:,None]
            return np.r_[-p[:,:2].min(0),p[:,:2].max(0)]
        zz=np.arange(0,85.5,.25)
        delta=np.array([limits(v,z)-limits(old,z) for z in zz])
        print('Extra extent vs V5 max mm (-X,-Y,+X,+Y)',delta.max(0),'at z mm',zz[delta.argmax(0)])
        for path in ['web/T10_V6.html','print/T10_V6.stl','geometry/T10_V6_air_m.obj']:
            shutil.copyfile(work/path,ROOT/path)


if __name__=='__main__':
    release()
