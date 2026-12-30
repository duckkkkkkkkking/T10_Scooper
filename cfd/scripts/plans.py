"""Generate deterministic, individually restartable Slurm array records."""
import sys, os, json, itertools
from pathlib import Path
STORE = Path(os.environ.get('CFD_STORE','.cfd')).resolve()
RUNS = STORE/'runs'


def base(name,mesh='c',**kw):
    spec = dict(design=name, mesh=mesh, gap=2 if name in ['V4','B','C','D'] else 1,
                fan='mid',power=2,res='mid',steps={'c':450,'m':650,'f':820,'x':1050}[mesh])
    spec.update(kw)
    return spec


def save(stage,items):
    root = STORE/'plans'/stage
    root.mkdir(parents=True,exist_ok=True)
    ids=[]
    for name,s in items:
        assert name not in ids
        (root/(name+'.json')).write_text(json.dumps(s,sort_keys=True))
        ids.append(name)
    (root/'list').write_text(''.join(n+'\n' for n in ids))
    print(len(ids))


def matrix(d,params=None):
    for f,p,r in itertools.product(('low','mid','high'),(1,2),('low','mid','high')):
        yield f'{d}-{f}{p}-{r}',base(d,**(params or {}),fan=f,power=p,res=r)


def gaps(d,params=None):
    for g in [0,1,2,3,4]:
        gap = g if d=='V4' else max(0,g-1)
        if g==0 and d!='V4':
            continue
        yield f'{d}-g{g}',base(d,**(params or {}),gap=gap)
    yield d+'-sealed',base(d,**(params or {}),gap=0,sealed=True)


def fixed(d,params=None):
    # Only the fan is removed for system curves. Compare duct-only losses on
    # a second branch with both leaks sealed and equal through-flow.
    for q in ([3,4,7,9,10,13,16,21] if d=='V4' else [1,2,3,4,5,7,10,13]):
        yield f'{d}-Q{q}',base(d,**(params or {}),fixed=q)
    for q in (1,2,3,4,6,8):
        yield f'{d}-D{q}',base(d,**(params or {}),fixed=q,gap=0,sealed=True)


def plan(stage):
    if stage=='pilot':
        for d in ('V4','V5'):
            yield d+'c',base(d,steps=320,pilot=True)
    elif stage in ('base','finebase'):
        for d in ('V4','V5'):
            for l in ('f' if stage=='finebase' else 'mc'):
                yield d+'_'+l,base(d,l)
        if stage=='finebase':
            return
        for d in 'BCDE':
            yield d+'_m',base(d,'m')
        for d in ('V4','V5'):
            yield from gaps(d)
            yield d+'-lam',base(d,'m',laminar=True,openBC=True,relax=True,steps=700)

    elif stage=='sweep':
        for d in ('V4','V5'):
            yield from fixed(d)
            yield from matrix(d)
    elif stage=='diagnose':
        for d in ('V4','V5'):
            for head in [160,300]:
                path=f'cfd/fan_curves/hypothetical_{head}Pa.csv'
                yield f'{d}-boost{head}',base(d,fan=f'custom{head}',curve=path,power=1,relax=True,openBC=True,steps=760)
            yield d+'-tape',base(d,power=1,gap=0,sealed=True)
        for d in 'BCDE':
            yield d+'-linear',base(d,power=1)
    elif stage=='extended':
        for d in ('V4','V5'):
            for q in ([28,36] if d=='V4' else [16]):
                yield f'{d}-Q{q}',base(d,fixed=q)
            for q in [10,12]:
                yield f'{d}-D{q}',base(d,fixed=q,gap=0,sealed=True)
    elif stage=='pressureV6':
        p=json.loads(Path('geometry/T10_V6_parameters.json').read_text())
        for head in (160,300):
            yield f'V6-boost{head}',base('V6',params=p,fan=f'custom{head}',power=1,steps=760,
                curve=f'cfd/fan_curves/hypothetical_{head}Pa.csv',openBC=True,relax=True)
    elif stage=='final':
        par = dict(params=json.loads(Path('geometry/T10_V6_parameters.json').read_text()))
        yield from matrix('V6',par)
        yield from fixed('V6',par)
        yield from gaps('V6',par)
        yield 'V6-Q16',base('V6',**par,fixed=16)
        for q in (10,12):
            yield f'V6-D{q}',base('V6',**par,fixed=q,gap=0,sealed=True)
    else:
        raise ValueError(stage)


if __name__=='__main__':
    save(sys.argv[1],plan(sys.argv[1]))
