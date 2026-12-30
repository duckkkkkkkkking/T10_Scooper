"""Seeded LHS followed by batch expected improvement with a Matérn 5/2 GP."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.distance import cdist
from scipy.special import ndtr
from scipy.stats import qmc
from plans import base, save, RUNS, STORE

limits=json.loads(Path('optimization/constraints/bounds.json').read_text())
lo,hi=np.array(list(limits.values())).T
SEED=410105
phases=['lhs','gp1','gp2']


def quality(m):
    return max(m['q_span_pct'],m['p_span_pct'],m['card_span_pct'],m['mass_err_pct'],
               m['card_err_pct']) < .5 and 0<m['duct_loss_Pa']<5 and m['mach']<.15


def proposal(stage):
    if stage=='lhs':
        return qmc.LatinHypercube(len(lo),seed=SEED).random(32)
    prior=history(phases[:phases.index(stage)])
    target=np.array([r['mdot_kg_s'] for r in prior])
    y=(target-target.mean())/target.std()
    X=(np.array([[r[k] for k in limits] for r in prior])-lo)/(hi-lo)
    def kernel(x,z):
        d=np.sqrt(5)*cdist(x,z)/.84
        return (1+d+d*d/3)*np.exp(-d)
    cf=cho_factor(kernel(X,X)+.0025*np.eye(len(X)))
    rng=np.random.default_rng(SEED+phases.index(stage))
    pool=np.vstack([rng.uniform(0,1,(6000,len(lo))),
          np.clip(X[y.argsort()[-6:]][rng.integers(0,6,6000)]+rng.normal(0,.155,(6000,len(lo))),0,1)])
    k=kernel(X,pool)
    mu=k.T@cho_solve(cf,y)
    sigma=np.sqrt(np.maximum(1e-10,1-(k*cho_solve(cf,k)).sum(0)))
    delta=mu-y.max()-.01
    ei=delta*ndtr(delta/sigma)+sigma*np.exp(-.5*(delta/sigma)**2)/np.sqrt(2*np.pi)
    batch=[]
    for _ in range(8):
        point=pool[ei.argmax()]
        batch.append(point)
        # Penalize nearby points while selecting a batch for the array.
        ei*=1-np.exp(-cdist(pool,point[None,:]).ravel()**2/.085)
    return np.asarray(batch)


def history(stages,only_fine=False):
    rows=[]
    for st in stages:
        folder=STORE/'plans'/st
        for id in (folder/'list').read_text().split():
            spec=json.loads((folder/(id+'.json')).read_text())
            if only_fine and spec['mesh']!='f':
                continue
            m=json.loads((RUNS/id/'metrics.json').read_text())
            if not quality(m):
                raise ValueError(('recompute',id))
            rows.append(dict(stage=st,**spec['params'],**m))
    return rows


def record(rows):
    with open('results/optimization/history.csv','w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def params(r):
    return {k:r[k] for k in limits}


def main(stage):
    if stage in phases:
        samples=proposal(stage)
        def specs():
            for i,x in enumerate(samples):
                key=stage+'_%02d'%i
                p=dict(zip(limits,(lo+x*(hi-lo)).round(5).tolist()))
                yield key,base(key,params=p)
        save(stage,specs())
    elif stage=='refine':
        rows=history(phases)
        record(rows)
        first=max(rows,key=lambda r:r['mdot_kg_s'])
        # Keep the mass-flow leader and compare variants within 0.10% of it.
        near=[r for r in rows if r['mdot_kg_s']>=.999*first['mdot_kg_s']]
        selected=[first]
        for metric,sign in [('duct_loss_Pa',1),('uniformity',-1)]:
            pool=[r for r in near if r not in selected]
            if not pool:
                pool=[r for r in rows if r not in selected]
            selected.append(min(pool,key=lambda r:sign*r[metric]))
        save(stage,[(r['case']+'_'+l,base(r['case'],l,params=params(r))) for l in ('f','m') for r in selected])
    elif stage in ('finechoice','choose'):
        fine=history(['refine'],only_fine=stage=='finechoice')
        if stage=='choose':
            record(history(phases)+fine)
        pool=[r for r in fine if r['mesh']=='f']
        assert len(pool)>=3
        best=max(r['mdot_kg_s'] for r in pool)
        near=[r for r in pool if r['mdot_kg_s']>=best*.999]
        def rank(r):
            # Sum ordinal ranks of secondary aerodynamic objectives. No material term.
            criteria=[('duct_loss_Pa',1),('uniformity',-1),('leak_pct',1),('reverse_vol_pct',1)]
            losses=sum(sign*other[k]<sign*r[k] for k,sign in criteria for other in near)
            return losses,r['duct_loss_Pa'],-r['mdot_kg_s']
        chosen=min(near,key=rank)
        Path('geometry/T10_V6_parameters.json').write_text(json.dumps(params(chosen),indent=2)+'\n')
        Path('results/optimization/selected.txt').write_text(chosen['design']+'\n')
        print(chosen)
    else:
        raise ValueError(stage)


if __name__=='__main__':
    main(sys.argv[1])
