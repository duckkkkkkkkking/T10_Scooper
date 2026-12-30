"""OpenCFD v2512 incompressible SST cases. Kinematic p in m2/s2."""
from pathlib import Path
import json, os, sys
import numpy as np
from mesh import generate,header
from geometry import ROOT

CFM, RHO, NU = .0004719474432, 1.184, 1.56e-5
FANS = json.loads((ROOT/'cfd/fan_curves/assumed.json').read_text())
FINS = json.loads((ROOT/'cfd/porous_media/assumed.json').read_text())


def porous(level):
    s,t,K = FINS[level]
    eps = s/(s+t)
    return 12/((s*.001)**2*eps), K/(.14*eps**2)


def fan_table(s):
    if 'curve' in s:
        return np.loadtxt(ROOT/s['curve'],delimiter=',',skiprows=1).T
    p,q = FANS[s['fan']]
    x = np.linspace(0,1,201)
    return np.array([x*q, p*9.80665*(1-x**s['power'])])


def write(path, body, kind='dictionary'):
    path = Path(path)
    path.write_text(header(path.name,kind)+body+'\n')


def field(var, dim, val, patch, bcs):
    kind = 'volVectorField' if var=='U' else 'volScalarField'
    content = 'dimensions ['+dim+' 0 0 0 0];\ninternalField '+val+';\nboundaryField\n{\n'
    for name in patch:
        bc = bcs.get(name,bcs['out'])
        content += ' '+name+' { type '+bc+'; }\n'
    write('0/'+var,content+'}\n',kind)


def build(spec):
    for d in ['constant','system','0']:
        Path(d).mkdir(exist_ok=True)
    info, patch = generate(spec)
    grid = np.load('grid.npz')
    z = grid['z']
    iz = grid['idx'][:,0]
    z0,zL,zc,zp,ze = grid['stations']
    d,f = porous(spec['res'])
    info.update(d=d,f=f,patches=patch)
    Path('meta.json').write_text(json.dumps(dict(spec=spec,info=info),indent=2))
    tables = fan_table(spec)
    qref = spec.get('fixed',2.3)
    if 'curve' in spec:
        qref=18 if spec['design']=='V4' else 9
    dp = np.interp(qref,*tables)/RHO
    curve = ' '.join('(%.11g %.11g)'%(q*CFM,p/RHO) for q,p in tables.T)
    pin = 'fanPressure; direction in; p0 uniform 0; fanCurve table ('+curve+'); value uniform '+str(dp)
    flow = 'pressureInletOutletVelocity; value uniform (0 0 0.18)'
    if 'fixed' in spec:
        dp = 0.
        pin = 'zeroGradient'
        flow = 'flowRateInletVelocity; volumetricFlowRate constant %.11g; value uniform (0 0 0.2)'%(qref*CFM)
    p = dp*np.clip((z[ze]-grid['xyz'][:,2])/(z[ze]-z[zp]),0,1)
    relief = 'totalPressure; p0 uniform 0; value uniform 0' if 'fixed' in spec or spec.get('openBC') else 'fixedValue; value uniform 0'
    field('p','0 2 -2','nonuniform List<scalar>\n%d\n(\n'%len(p)+'\n'.join('%.8g'%a for a in p)+'\n)',patch,
          dict(fan=pin,out=relief,wall='zeroGradient',finSide='zeroGradient'))
    field('U','0 1 -1','uniform (0 0 0)' if 'fixed' in spec else 'uniform (0 0 0.18)',patch,dict(fan=flow,out='pressureInletOutletVelocity; value uniform (0 0 0)',wall='noSlip',finSide='slip'))
    for name,dim,bc,init in [('k','0 2 -2','kqRWallFunction','0.002'),('omega','0 0 -1','omegaWallFunction; blending binomial','18')]:
        field(name,dim,'uniform '+init,patch,dict(fan='inletOutlet; inletValue uniform '+init+'; value uniform '+init,
              out='inletOutlet; inletValue uniform '+init+'; value uniform '+init,wall=bc+'; value uniform '+init,finSide='zeroGradient'))
    field('nut','0 2 -1','uniform 0',patch,dict(out='calculated; value uniform 0',wall='nutUSpaldingWallFunction; value uniform 0'))
    write('constant/transportProperties',f'transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] {NU};')
    write('constant/turbulenceProperties','simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }')
    write('constant/fvOptions',f'''sink
{{
 type explicitPorositySource; active true;
 explicitPorositySourceCoeffs
 {{
   selectionMode cellZone; cellZone fins; type DarcyForchheimer;
   DarcyForchheimerCoeffs
   {{
      d d [0 -2 0 0 0 0 0] ({8*d} {8*d} {d});
      f f [0 -1 0 0 0 0 0] ({8*f} {8*f} {f});
      coordinateSystem {{ type cartesian; origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }}
   }}
 }}
}}''')
    for name in ('fvSchemes','fvSolution'):
        body = (ROOT/'cfd/templates'/name).read_text()
        if spec.get('relax'):
            body = body.replace('0.30','0.20').replace('0.72','0.55')
        write('system/'+name,body)
    if spec.get('laminar'):
        write('constant/turbulenceProperties','simulationType laminar;')
    if spec.get('pilot'):
        path = Path('system/fvSchemes')
        path.write_text(path.read_text().replace('Gauss upwind','Gauss limitedLinear 1'))
    steps = spec['steps']
    funcs = ''
    for name in patch:
        if name in ('wall','finSide'):
            continue
        funcs += f'''
 flow_{name} {{
    type surfaceFieldValue; libs (fieldFunctionObjects);
    regionType patch; name {name}; operation sum; fields (phi);
    writeControl timeStep; writeInterval 5; writeFields false; log false;
 }}'''
    write('system/controlDict',f'''
application simpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime {steps}; deltaT 1;
writeControl timeStep; writeInterval {steps}; purgeWrite 1; writeFormat ascii;
writePrecision 10; timePrecision 9; writeCompression off; runTimeModifiable false;
functions
{{
 {funcs}
 p_in {{
    type surfaceFieldValue; libs (fieldFunctionObjects);
    regionType patch; name fan; operation areaAverage; fields (p);
    writeControl timeStep; writeInterval 5; writeFields false; log false;
 }}
 yPlus {{ type yPlus; libs (fieldFunctionObjects); writeControl writeTime; executeControl writeTime; }}
}}''')
    ranks = int(os.environ.get('SLURM_NTASKS',1))
    write('system/decomposeParDict',f'numberOfSubdomains {ranks}; method scotch;')


if __name__=='__main__':
    build(json.load(open(sys.argv[1])))
