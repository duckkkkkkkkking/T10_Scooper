"""Use conservative face flux for section integrals and operating-point closure."""
import os, sys, json, re, shutil, socket
from pathlib import Path
import numpy as np
from case import RHO, NU, CFM, fan_table, FINS


def read_field(path,patch=None):
    text = path.read_text()
    if patch is not None:
        text = re.split(r'\n\s*'+patch+r'\s*\n\s*\{',text,1)[1]
        text = re.split(r'\n\s*value\s+',text,1)[1]
    else:
        text = text.split('internalField',1)[1]
    m = re.search(r'nonuniform\s+List<(\w+)>\s+(\d+)\s*\(',text)
    s = text[m.end():].split(';')[0]
    data = np.fromstring(s.replace('(',' ').replace(')',' '),sep=' ')
    if m[1]=='vector':
        data=data.reshape(-1,3)
    assert len(data)==int(m[2])
    return data


def mean(x,w):
    return float(np.sum(x*w)/np.sum(w))


def measure(out):
    meta = json.loads(Path('meta.json').read_text())
    s, info = meta['spec'],meta['info']
    grid = np.load('grid.npz')
    z,iz,core = grid['z'],grid['idx'][:,0],grid['core']
    iz0,izL,izC,izP,izE = grid['stations']
    area, xyz = grid['area'],grid['xyz']
    sol = Path(str(s['steps']))
    u = read_field(sol/'U')
    p = read_field(sol/'p')*RHO
    speed = np.linalg.norm(u,axis=1)
    pt = p+.5*RHO*speed**2
    phi = read_field(sol/'phi')
    assert np.isfinite(u).all() and np.isfinite(p).all()
    def monitor(var):
        return np.loadtxt(next(Path('postProcessing',var,'0').glob('*.dat')))
    history = {'iteration':monitor('p_in')[:,0], 'in_static_Pa':monitor('p_in')[:,1]*RHO}
    for name in ('fan','exhaust','sata','gap'):
        history[name] = monitor('flow_'+name)[:,1]*(-1 if name=='fan' else 1) if name in info['patches'] else np.zeros(len(history['iteration']))
    q, card, sata, gap = [history[k][-1] for k in ['fan','exhaust','sata','gap']]
    assert q>0 and card>0
    def span(k):
        data=history[k][-12:]
        return 100*np.ptp(data)/max(abs(np.mean(data)),1e-10)
    # Interpolate p and kinetic energy at each internal plane, signed flux weighting.
    axial = phi[grid['axial']]
    a,b = grid['conn'].T
    section = []
    for i in range(iz0,izE+1):
        m = (iz[b]==i)&core[b]&core[a]
        left,right,w = a[m],b[m],axial[m]
        r = (z[i]-xyz[left,2])/(xyz[right,2]-xyz[left,2])
        def interp(f):
            return f[right]*r+f[left]*(1-r)
        ds = area[right]
        vel = w*1e6/ds
        umean = mean(vel,ds)
        ui = 1-mean(abs(vel-umean),ds)/(2*umean)
        section.append([z[i],ds.sum(),umean,mean(interp(p),ds),mean(interp(pt),w),
                        ui,w.sum()/CFM,mean(vel<0,ds)*100])
        if i==izC:
            entrance = vel
            polys = grid['base'][right]
    sec = np.array(section)
    mouth, lip, face, fin, back = sec[[0,izL-iz0,izC-iz0,izP-iz0,izE-iz0]]
    reverse = (iz>=iz0)&(iz<izL)&core
    volume = area*np.diff(z)[iz]
    recirc = 100*mean(u[reverse,2]<0, volume[reverse])
    # Use solved pressure for fixed-flow cases, fan curve otherwise.
    if 'fixed' in s:
        # Uniform normal flowRateInletVelocity on a planar inlet.
        pressure = history['in_static_Pa'][-1]+.5*RHO*(q/(info['fan_area_mm2']*1e-6))**2
    else:
        pressure = float(np.interp(q/CFM,*fan_table(s)))
    ypl = [0,0,0] if s.get('laminar') else Path('postProcessing/yPlus/0/yPlus.dat').read_text().strip().splitlines()[-1].split()
    log = Path('solve.log').read_text()
    checks = Path('check.log').read_text()
    assert 'Mesh OK.' in checks and 'End' in log
    s_gap,thick,_ = FINS[s['res']]
    vmax = speed.max()
    row = dict(**{k:v for k,v in s.items() if k!='params'},**{k:v for k,v in info.items() if k!='patches'},
        q_m3s=q,fan_cfm=q/CFM,card_cfm=card/CFM,mdot_kg_s=card*RHO,sata_cfm=sata/CFM,
        gap_cfm=gap/CFM,leak_cfm=(gap+sata)/CFM,leak_pct=100*(gap+sata)/q,
        mass_err_pct=100*abs(q-card-sata-gap)/q,card_err_pct=100*abs(face[6]*CFM-card)/card,
        duct_loss_Pa=mouth[4]-lip[4],inlet_pt_Pa=mouth[4],lip_pt_Pa=lip[4],
        card_p_Pa=face[3],card_pt_Pa=face[4],fin_dp_Pa=fin[3]-back[3],card_ms=face[2],
        uniformity=face[5],reverse_vol_pct=recirc,card_reverse_pct=face[7],
        fan_Pa=pressure,air_W=q*pressure,max_ms=vmax,mach=vmax/346,
        Re_card=face[2]*2*.01*.058/(.01+.058)/NU,Re_fin=face[2]*2*(s_gap+thick)*.001/NU,
        y_min=float(ypl[-3]),y_max=float(ypl[-2]),y_avg=float(ypl[-1]),
        q_span_pct=span('fan'),card_span_pct=span('exhaust'),p_span_pct=span('in_static_Pa'),
        nonOrtho=float(re.search('non-orthogonality Max: ([0-9.]+)',checks)[1]),
        skew=float(re.search('Max skewness = ([0-9.]+)',checks)[1]),
        wall_s=int(re.findall(r'ClockTime = (\d+) s',log)[-1]),
        ranks=int(re.search('nProcs : (\\d+)',log)[1]),host=socket.gethostname(),
        bound_k=log.count('bounding k,'),case=out.name)
    print(row,flush=True)
    np.savetxt(out/'history.csv',np.column_stack(list(history.values())),delimiter=',',comments='',header=','.join(history),fmt='%.10g')
    np.savetxt(out/'stations.csv',sec,delimiter=',',comments='',header='z_mm,A_mm2,U_ms,p_Pa,pt_Pa,uniformity,cfm,reverse_area_pct',fmt='%.9g')
    if s['mesh'] in ('m','f','x') and not s.get('fixed'):
        m = (iz>=iz0-1)&(iz<=izC)&core
        np.savez_compressed(out/'flow.npz',xyz=xyz[m].astype('f'),u=u[m].astype('f'),p=p[m].astype('f'),
                            z=z,iz=iz[m],base=grid['base'][m].astype('f'),invel=entrance,polys=polys,
                            ix=grid['idx'][m,2],iy=grid['idx'][m,1],refs=grid['stations'])
    for file in ('meta.json','check.log'):
        shutil.copyfile(file,out/file)
    (out/'solve.log').write_text('\n'.join(log.splitlines()[-72:]))
    (out/'metrics.tmp').write_text(json.dumps(row,indent=2,allow_nan=False))
    (out/'metrics.tmp').replace(out/'metrics.json')


if __name__=='__main__':
    measure(Path(sys.argv[1]))
