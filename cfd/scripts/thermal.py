"""Steady 1-D coupled fin/base heat spreading and air energy balances."""
from pathlib import Path
import numpy as np
from case import CFM,FINS,RHO
CP=1006.


def equivalent(mdot,level='mid',n=100,ks=180.,base=.002):
    s,t,_=FINS[level]
    s,t=s*.001,t*.001
    H,W,L=.010,.058,.14
    count=W/(s+t)
    h=7.541*.0262/(2*s)
    m=np.sqrt(2*h/(ks*t))
    eta=np.tanh(m*H)/(m*H)
    UA=h*L*count*(s+eta*2*H)
    C=mdot*CP
    eff=1-np.exp(-UA/(C*n))
    # Tair[j] is the inlet, wall[j] covers one length dx. Eliminate air
    # recursively, then solve for wall rise above ambient at a 1 W load.
    air=np.zeros((n+1,n))
    for j in range(n):
        air[j+1]=(1-eff)*air[j]
        air[j+1,j]+=eff
    K=ks*(base*W+count*H*t)/(L/n)
    grad=np.diff(np.eye(n),axis=0)
    mat=C*np.diff(air,axis=0)+K*(grad.T@grad)
    wall=np.linalg.solve(mat,np.full(n,1/n))
    fluid=air@wall
    assert abs(C*fluid[-1]-1)<1e-8 and np.min(wall-fluid[1:])>0
    return dict(h_W_m2K=h,fin_eta=eta,UA_W_K=UA,R_air_K_W=fluid[-1],
                R_sink_mean_K_W=wall.mean(),R_sink_max_K_W=wall.max())


def thermal(rows):
    for r in rows:
        mdot=r['mdot_kg_s']
        model=equivalent(mdot,r['res'])
        for ambient in [25,35]:
            for power in [70,100,150,200]:
                da=power*model['R_air_K_W']
                yield dict(design=r['design'],case=r['case'],mdot_kg_s=mdot,
                           air_in_C=ambient,heat_W=power,air_delta_K=da,
                           air_out_C=ambient+da,sink_max_C=ambient+power*model['R_sink_max_K_W'],
                           sink_mean_C=ambient+power*model['R_sink_mean_K_W'],**model)


def targets(curves):
    """Inverse interpolation, no extrapolation past simulated system curves."""
    for name in ['V4','V5','V6']:
        for sealed in (False,True):
            group=sorted([r for r in curves if r['design']==name and
                          r.get('sealed',False)==sealed],key=lambda r:r['fan_cfm'])
            x=[r['card_cfm'] for r in group]
            assert min(np.diff(x))>0
            for dt in (30,40):
                for W in (70,100,150,200):
                    q=W/(dt*CP*RHO*CFM)
                    row=dict(design=name,sealed=sealed,heat_W=W,air_delta_K=dt,
                             required_card_cfm=q)
                    if x[0]<=q<=x[-1]:
                        for key in ('fan_cfm','fan_Pa'):
                            row[key]=np.interp(q,x,[r[key] for r in group])
                        row['mmH2O_at_flow']=row['fan_Pa']/9.80665
                    else:
                        row.update(fan_cfm=None,fan_Pa=None,mmH2O_at_flow=None)
                    yield row
