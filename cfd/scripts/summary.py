"""Archive compact evidence, compare matched assemblies and invert P-Q curves."""
import csv,json,shutil
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from case import FANS
from plans import RUNS,STORE
from thermal import thermal, targets

DEST=Path('results')
DESIGNS=('V4','V5','V6')


def read(id):
    return json.loads((RUNS/id/'metrics.json').read_text())


def plan_rows(phase):
    ids=(STORE/'plans'/phase/'list').read_text().split()
    return [read(i) for i in ids if 'testQ' not in i]


def export(file,rows):
    rows=list(rows)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (DEST/file).open('w') as f:
        w=csv.DictWriter(f,fields,lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def operating_points(curves,sens):
    for d in DESIGNS:
        pairs=sorted((m['fan_cfm'],m['fan_Pa']) for m in curves if m['design']==d and not m.get('sealed'))
        x,y=np.array(pairs).T
        assert np.all(np.diff(y)>0)
        sy=PchipInterpolator(x,y)
        for m in sens:
            if m['res']!='mid' or m['design']!=d:
                continue
            static,free=FANS[m['fan']]
            fn=lambda q: static*9.80665*(1-(q/free)**m['power'])
            q=brentq(lambda a: sy(a)-fn(a),x[0],x[-1])
            yield dict(design=d,fan=m['fan'],power=m['power'],fixed_curve_root_cfm=q,
                       fixed_curve_Pa=fn(q),fanPressure_cfm=m['fan_cfm'],
                       fanPressure_Pa=m['fan_Pa'],difference_pct=100*(q/m['fan_cfm']-1))


def final():
    selected=Path('results/optimization/selected.txt').read_text().strip()
    def row(d,l):
        a=read(selected if d=='V6' and l=='c' else (selected if d=='V6' else d)+'_'+l)
        return dict(a,design=d)
    grids=[row(d,l) for d in DESIGNS for l in 'cmf']
    for r in grids:
        t=row(r['design'],'f')
        for k in ['card_cfm','fan_cfm','duct_loss_Pa','uniformity','card_p_Pa','leak_pct']:
            r[k+'_vs_fine_pct']=100*(r[k]/t[k]-1)
    export('baseline/grids.csv',grids)
    fine=[row(d,'f') for d in DESIGNS]
    export('baseline/nominal.csv', fine)
    for r in grids:
        for field in ['stations','history']:
            shutil.copyfile(RUNS/r['case']/(field+'.csv'),DEST/'baseline'/(r['design']+'_'+r['mesh']+'_'+field+'.csv'))
    base=plan_rows('base')
    sweep=plan_rows('sweep')+plan_rows('final')
    extra=plan_rows('extended') if (STORE/'plans/extended/list').exists() else []
    gaps=[r for r in base+sweep if '-g' in r['case'] or '-sealed' in r['case']]
    export('baseline/gap_scan.csv',gaps)
    export('baseline/pilot.csv', [read(i+'c') for i in ('V4','V5')])
    export('baseline/laminar.csv',[r for r in base if r.get('laminar')])
    changes=[row('V4','m')]+[read(k+'_m') for k in 'BCDE']+[row('V5','m')]
    for code,r in zip('ABCDEF',changes):
        r['id']=code
        r['delta_card_pct']=100*(r['card_cfm']/changes[0]['card_cfm']-1)
        r['delta_leak_pp']=r['leak_pct']-changes[0]['leak_pct']
        r['delta_loss_Pa']=r['duct_loss_Pa']-changes[0]['duct_loss_Pa']
    export('ablation/individual.csv',changes)
    trials=plan_rows('diagnose')+plan_rows('pressureV6')
    export('ablation/linear.csv',[read('V4-mid1-mid')]+[a for a in trials if '-linear' in a['case']]+[read('V5-mid1-mid')])
    export('baseline/pressure_trials.csv',[a for a in trials if '-linear' not in a['case']])
    curves=[r for r in sweep+extra if 'fixed' in r]
    sens=[r for r in sweep if 'fixed' not in r and r not in gaps]
    assert len(sens)==54
    for r in sens:
        for d in ('V4','V5'):
            ref=next(a for a in sens if a['design']==d and all(r[k]==a[k] for k in ['fan','res','power']))
            r['gain_vs_'+d+'_pct']=100*(r['card_cfm']/ref['card_cfm']-1)
    export('baseline/fixed_flow.csv',curves)
    export('baseline/sensitivity.csv',sens)
    export('baseline/intersections.csv',operating_points(curves,sens))
    export('thermal/nominal.csv',thermal(fine))
    export('thermal/sensitivity.csv',thermal(sens))
    export('thermal/fan_requirements.csv',targets(curves))
    allrows=[r for r in base if r['mesh']!='f']+fine[:2]+sweep+extra+trials+sum((plan_rows(i) for i in ['lhs','gp1','gp2','refine']),[])
    export('baseline/quality.csv',({k:r.get(k) for k in
        'case mesh nCells ranks host wall_s nonOrtho skew y_min y_avg y_max mach Re_card Re_fin bound_k mass_err_pct card_err_pct q_span_pct card_span_pct p_span_pct'.split()} for r in allrows))
    for r in allrows:
        if max(r[k] for k in ['mass_err_pct','card_err_pct','q_span_pct','card_span_pct','p_span_pct'])>.5 or not 0<r['mach']<.3:
            print('Inspect',r['case'])
    print(len(allrows),'production runs',sum(r['wall_s']*r['ranks'] for r in allrows)/3600,'solver core-hours')


if __name__=='__main__':
    final()
