"""Independent completion gates. Reject unconverged operating points and stale runs."""
import sys,csv,json
from pathlib import Path
import numpy as np
from case import CFM,RHO,FANS
from summary import read
from plans import RUNS
from thermal import CP


def check(m):
    assert m['mass_err_pct']<.5 and m['card_err_pct']<.5, m['case']
    assert max(m['card_span_pct'],m['q_span_pct'],m['p_span_pct'])<.5, m['case']
    assert m['mach']<.3 and m['mdot_kg_s']>0, m['case']
    assert abs(m['mdot_kg_s']-CFM*RHO*m['card_cfm'])<1e-11
    assert 'Mesh OK.' in (RUNS/m['case']/'check.log').read_text()
    if m.get('fixed'):
        assert abs(m['fan_cfm']-m['fixed'])<1e-4
    elif 'curve' not in m:
        p,q=FANS[m['fan']]
        assert abs(p*9.80665*(1-(m['fan_cfm']/q)**m['power'])-m['fan_Pa'])<.001
    assert m['duct_loss_Pa']>0 and m['fin_dp_Pa']>0, m['case']


def rows(group):
    with open('results/'+group+'.csv') as f:
        return list(csv.DictReader(f))


if __name__=='__main__':
    if sys.argv[1:]==['pilot']:
        for name in ('V4c','V5c'):
            check(read(name))
        print('Pilot cases satisfy balance, flow, pressure and Mach gates')
        sys.exit()
    allrows=rows('baseline/quality')
    assert len({r['case'] for r in allrows})==len(allrows)==200
    for r in allrows:
        check(read(r['case']))
    assert len(rows('baseline/nominal'))==3
    assert len(rows('baseline/sensitivity'))==54
    assert len(rows('thermal/sensitivity'))==432
    assert len(rows('thermal/fan_requirements'))==48
    assert all(float(r['fan_Pa'])>0 for r in rows('thermal/fan_requirements'))
    assert len(rows('baseline/fixed_flow'))==52
    assert len(rows('baseline/intersections'))==18
    assert len(rows('baseline/grids'))==9
    assert len(rows('ablation/individual'))==6
    assert len(rows('optimization/history'))==54
    assert len(rows('thermal/nominal'))==24
    for r in rows('thermal/nominal')+rows('thermal/sensitivity'):
        assert abs(float(r['air_delta_K'])*CP*float(r['mdot_kg_s'])-float(r['heat_W']))<1e-5
        assert float(r['sink_max_C'])>=float(r['sink_mean_C'])>float(r['air_in_C'])
    for d in ('V4','V5'):
        u=json.load(open(f'results/baseline/{d}_URANS.json'))
        assert u['mass_err_max']<.5 and abs(u['window_drift_pct'])<.5
    assert len(list(Path('results/figures').glob('*.png')))>=13
    assert Path('results/figures/T10_CFD.pdf').stat().st_size>10000
    print('Checked',len(allrows),'production runs, 2 URANS checks, heat balances and figure set')
