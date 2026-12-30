"""A short URANS check, restarting a fully converged steady inlet and flow field."""
import json,re,sys
from pathlib import Path
import numpy as np
from case import RHO,CFM
from plans import RUNS

N=2400
dt=.0001
spec=json.loads(Path('meta.json').read_text())['spec']
t0=spec['steps']
if sys.argv[1]=='setup':
    def change(name,pairs):
        p=Path('system')/name
        s=p.read_text()
        for a,b in pairs:
            assert a in s,a
            s=s.replace(a,b)
        p.write_text(s)
    change('fvSchemes',[('steadyState','backward'),('bounded Gauss','Gauss')])
    p=Path('system/fvSolution')
    s=p.read_text().split('SIMPLE')[0].replace('"(U|k|omega)"','pFinal { $p; relTol 0.005; }\n    "((U|k|omega)(Final)?)"')
    p.write_text(s+'PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; momentumPredictor yes; }\n')
    change('controlDict',[('simpleFoam','pimpleFoam'),('deltaT 1;',f'deltaT {dt};'),
          (f'endTime {t0};',f'endTime {t0+N*dt};'),(f'writeInterval {t0};',f'writeInterval {N};')])
else:
    folder=Path('postProcessing')
    def probe(var):
        return np.loadtxt(next((folder/var/str(t0)).glob('*.dat')))
    t,p=probe('p_in').T
    assert len(t)==N//5 and abs(t[-1]-t0-N*dt)<1e-6
    def q(key):
        return probe('flow_'+key)[:,1]/CFM if (folder/('flow_'+key)).exists() else np.zeros(len(t))
    fan,card,sata,gap=-q('fan'),q('exhaust'),q('sata'),q('gap')
    log=Path('pimple.log').read_text()
    co=np.array(re.findall(r'Courant Number mean: [0-9.eE+-]+ max: ([0-9.eE+-]+)',log),float)
    arr=np.column_stack([t-t0,fan,card,sata,gap,p*RHO,100*abs(fan-card-sata-gap)/fan])
    block=arr[len(t)//2:]
    mid=len(block)//2
    ref=json.loads((RUNS/(spec['design']+'_c')/'metrics.json').read_text())
    report=dict(design=spec['design'],dt=dt,steps=N,maxCo=float(co.max()),mean_peakCo=float(co.mean()),
                fan_cfm=block[:,1].mean(),card_cfm=block[:,2].mean(),sata_cfm=block[:,3].mean(),gap_cfm=block[:,4].mean(),
                card_std=block[:,2].std(),static_Pa=block[:,5].mean(),mass_err_max=block[:,6].max(),
                window_drift_pct=100*(block[mid:,2].mean()/block[:mid,2].mean()-1),
                vs_steady_pct=100*(block[:,2].mean()/ref['card_cfm']-1))
    dst=Path(sys.argv[2])
    np.savetxt(dst/(spec['design']+'_URANS.csv'),arr,delimiter=',',comments='',
              header='time_s,fan_cfm,card_cfm,sata_cfm,gap_cfm,fan_static_Pa,mass_err_pct',fmt='%.9g')
    (dst/(spec['design']+'_URANS.json')).write_text(json.dumps(report,indent=2)+'\n')
    print(report)
