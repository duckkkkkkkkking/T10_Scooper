"""Paired physical sections, streamlines and operating points. SI except CAD mm."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt, font_manager, colors
from matplotlib.collections import PolyCollection
from matplotlib.backends.backend_pdf import PdfPages
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from plans import RUNS,STORE
from case import FANS

font=STORE/'noto.otf'
font_manager.fontManager.addfont(font)
ink='#142e42'
sub='#476379'
pal=['#b44d21','#006e88','#5b43a5']
plt.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),
    'font.size':10,'axes.titlesize':12,'axes.titleweight':'bold','text.color':ink,
    'axes.labelcolor':sub,'axes.edgecolor':'#bccee1','xtick.color':sub,'ytick.color':sub,
    'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white',
    'axes.unicode_minus':False,'legend.frameon':False,'pdf.fonttype':42})
DEST=Path('results/figures')
designs=['V4','V5','V6']
nominal='细网格  ·  中档假设风扇  /  二次 P–Q  ·  中档等效鳍片  ·  卡端间隙 2 / 1 / 1 mm'
pdf=None


def save(fig,name):
    fig.savefig(DEST/(name+'.png'),dpi=190,bbox_inches='tight',pad_inches=.18)
    pdf.savefig(fig,bbox_inches='tight',pad_inches=.18,dpi=175)
    plt.close(fig)


def title(fig,head,desc=nominal):
    fig.text(.05,.959,head,fontsize=17,weight='bold',va='top')
    fig.text(.05,.895,desc,fontsize=10,color=sub,va='top')


def series(file):
    with open('results/'+file+'.csv') as f:
        return list(csv.DictReader(f))


def col(rows,key):
    return np.asarray([float(r[key]) for r in rows])


def load(id):
    return dict(np.load(RUNS/id/'flow.npz'))


def perimeter(f,i):
    m=f['iz']==i
    xy=f['base'][m]
    xx,yy=f['ix'][m],f['iy'][m]
    return np.vstack([xy[yy==yy.min(),0],xy[xx==xx.max(),1],
                      xy[yy==yy.max(),2][::-1],xy[xx==xx.min(),3][::-1]])


def slice_data(f,axis):
    # Cell-centred inverse-distance interpolation between the nearest eight
    # centres. Clip each cut to intersections with the swept mesh boundary.
    mid=[-11,18][axis]
    za,zb=f['refs'][:2]
    zlist=f['z'][za:zb+1]
    bands=[]
    for i in range(za,zb+1):
        loop=perimeter(f,i)
        x,y=loop[:,axis],loop[:,1-axis]
        end=np.roll(x,-1)
        m=(x<=mid)!=(end<=mid)
        vals=y[m]+(mid-x[m])/(end[m]-x[m])*(np.roll(y,-1)[m]-y[m])
        bands.append([vals.min(),vals.max()])
    zz=np.linspace(0,zlist[-1],365)
    u,v=[np.interp(zz,zlist,r) for r in np.asarray(bands).T]
    a=np.linspace(-58,58,420)
    Z,A=np.meshgrid(zz,a)
    good=(A>=u)&(A<=v)
    xyz=np.column_stack([np.full(good.sum(),mid),A[good],Z[good]])
    if axis==1:
        xyz=xyz[:,[1,0,2]]
    tree=cKDTree(f['xyz'])
    dist,ids=tree.query(xyz,k=8)
    w=1/np.maximum(.02,dist)**2
    U=f['u']
    vel=np.linalg.norm(U,axis=1)
    data=np.column_stack([vel,f['p'],f['p']+.592*vel**2,U[:,2]])
    field=np.full((len(a),len(zz),4),np.nan)
    field[good]=(w[...,None]*data[ids]).sum(1)/w.sum(1)[:,None]
    return Z,A,field,zz,u,v


def slices(flows):
    longitudinal=[slice_data(f,0) for f in flows]
    horizontal=[slice_data(f,1) for f in flows]
    for name,ds,key,head,label,low,high,cmap in [
       ('longitudinal',longitudinal,0,'纵向速度场    X = −11 mm','速度大小  (m/s)',0,4.2,'viridis'),
       ('horizontal',horizontal,0,'水平速度场    Y = 18 mm','速度大小  (m/s)',0,4.2,'viridis'),
       ('pressure',longitudinal,1,'静压    X = −11 mm','表压  (Pa)',20,30,'cividis'),
       ('total',longitudinal,2,'总压    X = −11 mm','总表压  (Pa)',26,30,'plasma'),
       ('backflow',longitudinal,3,'轴向回流    X = −11 mm','轴向速度  (m/s)',-.18,.18,'RdBu')]:
        fig,axs=plt.subplots(1,3,figsize=(12.2,5.95))
        fig.subplots_adjust(left=.065,right=.89,bottom=.14,top=.78,wspace=.17)
        title(fig,head,nominal if key!=3 else '红色表示轴向速度为负，蓝色表示正向流动。色标截断以突出零速附近的结构。')
        for j,(ax,(Z,A,F,z,a,b)) in enumerate(zip(axs,ds)):
            var=F[:,:,key]
            im=ax.pcolormesh(Z,A,var,shading='auto',vmin=low,vmax=high,cmap=cmap,rasterized=True)
            ax.plot(z,a,color=ink,lw=.7)
            ax.plot(z,b,color=ink,lw=.7)
            ax.set(aspect='equal',xlim=(0,87),ylim=(58,-58),xticks=[0,20,40,60,80],xlabel='Z  (mm)')
            ax.set_title(designs[j],color=pal[j],loc='left')
            if j==0:
                ax.set_ylabel(('X' if ds is horizontal else 'Y')+'  (mm)')
            else:
                ax.tick_params(labelleft=False)
        fig.colorbar(im,cax=fig.add_axes([.91,.19,.015,.53]),label=label,extend='both')
        save(fig,name)
    fig,axs=plt.subplots(1,3,figsize=(10,6.7))
    title(fig,'显卡入口的法向速度分布','由面通量除以面面积得到，红色为局部回流。入口净截面为 10 × 58 mm。')
    fig.subplots_adjust(left=.09,right=.82,top=.785,bottom=.12)
    for j,(f,ax) in enumerate(zip(flows,axs)):
        poly=PolyCollection(f['polys'],array=f['invel'],edgecolors='face',linewidth=.2,
            cmap='RdBu',norm=colors.TwoSlopeNorm(0,-1.5,3.5))
        ax.add_collection(poly)
        ax.set(xlim=(-16,-6),ylim=(47,-11),aspect='equal',xticks=[-16,-11,-6],xlabel='X  (mm)')
        ax.set_title(designs[j],color=pal[j])
        if j==0:
            ax.set_ylabel('Y  (mm)')
    fig.colorbar(poly,cax=fig.add_axes([.855,.20,.017,.5]),label='法向速度  (m/s)',extend='both')
    save(fig,'card')


def streamlines(flows):
    fig=plt.figure(figsize=(13,5.6))
    title(fig,'内腔三维流线','同一组起点，按稳态速度场积分至罩口。曲线颜色对应局部速度，线条数量不代表流量。')
    norm=colors.Normalize(0,4)
    for j,f in enumerate(flows):
        ax=fig.add_axes([.008+j*.326,.165,.324,.63],projection='3d')
        za,zb=f['refs'][:2]
        tree=cKDTree(f['xyz'])
        def velocity(p):
            dist,k=tree.query(p,k=10)
            w=1/(dist**2+.03)
            return (w[:,:,None]*f['u'][k]).sum(1)/w.sum(1)[:,None]
        starts=np.array([[x,y,1.] for x in [-32,-19,-5,10,24,34] for y in [-24,-10,6,20,31]])
        p=starts[velocity(starts)[:,2]>.02]
        tracks=[]
        # Midpoint integration with 0.48 mm arc-length steps, no division by Uz.
        def step(p):
            u=velocity(p)
            return .48*u/np.maximum(1e-10,np.linalg.norm(u,axis=1)[:,None])
        for _ in range(370):
            tracks.append(p)
            p=p+step(p+step(p)*.5)
        tracks=np.array(tracks)
        for i in [za,za+(zb-za)//3,za+2*(zb-za)//3,zb]:
            x,y=perimeter(f,i).T
            ax.plot(np.r_[x,x[0]],np.full(len(x)+1,f['z'][i]),-np.r_[y,y[0]],color=ink,alpha=.43,lw=.68)
        from matplotlib.path import Path as MPath
        hulls={i:MPath(perimeter(f,i)) for i in range(za,zb)}
        for pts in tracks.transpose(1,0,2):
            valid=(pts[:,2]<f['z'][zb])&(pts[:,2]>0)
            # Stop the streamline as soon as it reaches the discrete wall.
            kk=np.searchsorted(f['z'],pts[:,2],side='right')-1
            for i in np.unique(kk[valid]):
                valid[kk==i]&=hulls[i].contains_points(pts[kk==i,:2])
            pts=pts[np.logical_and.accumulate(valid)]
            if len(pts)<4:
                continue
            q=pts[:,[0,2,1]]*[1,1,-1]
            lines=Line3DCollection(np.stack([q[:-1],q[1:]],axis=1),cmap='viridis',norm=norm,lw=1.35)
            lines.set_array(np.linalg.norm(velocity(pts[:-1]),axis=1))
            ax.add_collection3d(lines,autolim=False)
        ax.set(xlim=(-57,57),ylim=(0,87),zlim=(-48,56))
        ax.set_box_aspect([114,87,104],zoom=1.28)
        ax.set_axis_off()
        ax.view_init(elev=22,azim=-32)
        ax.set_title(designs[j],color=pal[j],y=.94)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='viridis'),cax=fig.add_axes([.29,.107,.42,.024]),
                 orientation='horizontal',label='速度大小  (m/s)',extend='max')
    save(fig,'streamlines')


def line_figure():
    fig,axs=plt.subplots(1,3,figsize=(13,5.3))
    fig.subplots_adjust(top=.73,bottom=.17,left=.07,right=.976,wspace=.32)
    title(fig,'沿罩体的截面变化','面积取自体网格，速度按净体积通量计算，总压按有符号面通量加权。曲线截止于罩口。')
    for k,(ax,key,label) in enumerate(zip(axs,['A_mm2','U_ms','pt_Pa'],['截面积  (mm²)','截面平均轴向速度  (m/s)','总表压  (Pa)'])):
        for j,d in enumerate(designs):
            rows=series('baseline/'+d+'_f_stations')
            z=col(rows,'z_mm')
            m=z<=(84.5 if j==0 else 85.5)
            ax.plot(z[m],col(rows,key)[m],label=d,lw=2,ls=['-','-','--'][j],color=pal[j])
        ax.grid(alpha=.18)
        ax.set(xlabel='Z  (mm)',xticks=[0,20,40,60,80])
        ax.set_title(label,loc='left')
    axs[0].legend()
    save(fig,'axial')
    fig,axs=plt.subplots(1,3,figsize=(13,5.3))
    fig.subplots_adjust(top=.74,bottom=.17,left=.075,right=.975,wspace=.35)
    title(fig,'细网格收敛历史','监测点每 5 步写入。虚线为 V6。平衡误差由所有开口的净通量相加后除以入口流量。')
    for j,d in enumerate(designs):
        seq=series('baseline/'+d+'_f_history')
        total=col(seq,'fan')
        series_y=[col(seq,'exhaust')/.0004719474432,col(seq,'in_static_Pa'),
                abs((total-col(seq,'exhaust')-col(seq,'gap')-col(seq,'sata'))/total)*100]
        for ax,y in zip(axs,series_y):
            ax.plot(col(seq,'iteration'),y,label=d,lw=1.5,ls='--' if j==2 else '-',color=pal[j])
    axs[2].set_yscale('log')
    axs[2].axhline(.5,color='#9c363c',ls=':',lw=1.2)
    for ax,t in zip(axs,['穿卡风量  (CFM)','风扇面平均静表压  (Pa)','质量不平衡  (%)']):
        ax.grid(alpha=.18)
        ax.set_title(t,loc='left')
        ax.set_xlabel('SIMPLE 迭代步')
    axs[0].legend()
    save(fig,'convergence')


def curves():
    pts=series('baseline/fixed_flow')
    inter=series('baseline/intersections')
    fig,axs=plt.subplots(1,3,figsize=(13,5.5))
    fig.subplots_adjust(top=.75,bottom=.18,left=.063,right=.98,wspace=.16)
    title(fig,'风扇与系统的工作点','中阻力，开放缝隙。深色线为固定流量 CFD 插值，圆点为交点，叉号为 fanPressure 直接求解。实线二次，虚线线性。')
    for i,(d,ax) in enumerate(zip(designs,axs)):
        selected=sorted([r for r in pts if r['design']==d and r['sealed']!='True'],key=lambda r:float(r['fan_cfm']))
        x,y=col(selected,'fan_cfm'),col(selected,'fan_Pa')
        xx=np.linspace(min(x),max(x),400)
        ax.plot(xx,PchipInterpolator(x,y)(xx),lw=2.2,color=ink)
        ax.scatter(x,y,s=14,color=ink)
        for j,(f,(p,q)) in enumerate(FANS.items()):
            for power in (1,2):
                xx=np.linspace(0,16,80)
                ax.plot(xx,p*9.80665*(1-(xx/q)**power),ls='--' if power==1 else '-',lw=1.3,color=pal[j],
                        label=str(p)+' mmH2O' if power==2 else None)
                pt=next(r for r in inter if r['design']==d and r['fan']==f and int(r['power'])==power)
                ax.scatter(float(pt['fixed_curve_root_cfm']),float(pt['fixed_curve_Pa']),s=52,edgecolor=pal[j],
                           facecolor='white',lw=1.6,zorder=5)
                ax.scatter(float(pt['fanPressure_cfm']),float(pt['fanPressure_Pa']),s=25,marker='x',color=ink,lw=1,zorder=6)
        ax.grid(alpha=.18)
        ax.set(xlim=(0,16),ylim=(0,73),xlabel='风扇总风量  (CFM)')
        ax.set_title(d,loc='left',color=pal[i])
        if i==0:
            ax.set_ylabel('压升  (Pa)')
    axs[1].legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.19))
    save(fig,'operating')
    fig,axs=plt.subplots(1,2,figsize=(11.7,5.4))
    fig.subplots_adjust(top=.73,bottom=.15,left=.08,right=.974,wspace=.23)
    title(fig,'固定流量下的压力需求','左图只取密封罩的入口至罩口。右图保留两处实际建模的旁通，包含等效鳍片和出口。')
    for j,d in enumerate(designs):
        for i,ax in enumerate(axs):
            rows=sorted([r for r in pts if r['design']==d and (r['sealed']=='True')==(i==0)],key=lambda r:float(r['card_cfm']))
            ax.plot(col(rows,'card_cfm'),col(rows,['duct_loss_Pa','fan_Pa'][i]),label=d,color=pal[j],
                    marker=['o','s','+'][j],mfc='white',ls='--' if j==2 else '-',lw=1.8,ms=5)
            ax.grid(alpha=.18)
            ax.set(xlabel='穿卡风量  (CFM)',ylabel='压差  (Pa)')
            ax.set_title(['密封导风罩总压损失','开放系统所需风扇压力'][i],loc='left')
    axs[0].legend()
    save(fig,'resistance')


def summary_plots():
    rows=series('thermal/nominal')
    fig,axs=plt.subplots(1,2,figsize=(11.7,5.5))
    fig.subplots_adjust(top=.735,bottom=.17,left=.075,right=.98,wspace=.22)
    title(fig,'等效热模型    温升随负载的变化','定物性、全部功率进入卡内空气。25°C 和 35°C 的温升相同。大温差区仅供比较，图中不含芯片结温。')
    for j,d in enumerate(designs):
        seq=[r for r in rows if r['design']==d and r['air_in_C']=='25']
        for k,key in enumerate(['R_air_K_W','R_sink_max_K_W']):
            ax=axs[k]
            xx=np.r_[0,col(seq,'heat_W')]
            ax.plot(xx,xx*float(seq[0][key]),label=d,color=pal[j],marker=['o','s','+'][j],
                    mfc='white',ls='--' if j==2 else '-',lw=1.9)
            ax.set(xlabel='热功率  (W)',ylabel='相对进气的温升  (K)',xticks=xx)
            ax.set_title(['排气混合平均温升','散热器最高等效温升'][k],loc='left')
            ax.grid(alpha=.18)
    axs[0].legend()
    save(fig,'thermal')
    fig,axs=plt.subplots(1,2,figsize=(12.4,5.7))
    fig.subplots_adjust(top=.743,bottom=.145,left=.08,right=.97,wspace=.29)
    title(fig,'漏风去向与单因素贡献','中网格，基准装配。每个单因素试验均从 V4 单独修改，贡献不能直接相加。')
    rows=series('ablation/individual')
    y=np.arange(len(rows))
    left=np.zeros(len(rows))
    for key,name,color in zip(['card_cfm','gap_cfm','sata_cfm'],['穿卡','卡端漏风','SATA 旁通'],['#087875','#82bdc7','#de9350']):
        a=col(rows,key)
        axs[0].barh(y,a,left=left,color=color,label=name,height=.59)
        left+=a
    labels=['A   V4','B   封底','C   扩口','D   平滑','E   加长','F   V5']
    axs[0].set(yticks=y,yticklabels=labels,xlabel='体积流量  (CFM)')
    axs[0].invert_yaxis()
    axs[0].legend(ncol=3,loc='lower left',bbox_to_anchor=(0,.999))
    x=col(rows,'delta_card_pct')
    axs[1].barh(y,x,height=.49,color=['#adbcc7']+['#087875' if a>0 else '#de9350' for a in x[1:]])
    for i,v in enumerate(x):
        axs[1].text(max(0,v)+.04,i,f'{v:+.3f}%',va='center',fontsize=9.5)
    axs[1].set(yticks=y,yticklabels=list('ABCDEF'),xlabel='相对 V4 的有效流量变化  (%)',xlim=(min(-.15,min(x)-.06),max(x)*1.4))
    axs[1].set_title('穿卡风量变化',loc='left')
    axs[1].axvline(0,color=ink,lw=.7)
    axs[1].invert_yaxis()
    save(fig,'ablation')
    fig,axs=plt.subplots(1,2,figsize=(11.7,5.5))
    fig.subplots_adjust(top=.735,bottom=.20,left=.08,right=.97,wspace=.26)
    title(fig,'形状搜索和网格敏感性','左图放大显示粗网格的微小变化，不能据此认定优劣。右图为同工况下的独立复算。')
    hist=series('optimization/history')
    grids=series('baseline/grids')
    ref=float(next(r for r in grids if r['design']=='V5' and r['mesh']=='c')['card_cfm'])
    for j,stage in enumerate(['lhs','gp1','gp2']):
        sel=[r for r in hist if r['stage']==stage]
        axs[0].scatter(col(sel,'duct_loss_Pa'),100*(col(sel,'card_cfm')/ref-1),label=['LHS','GP 1','GP 2'][j],
                       color=pal[j],s=30,alpha=.79)
    for j,d in enumerate(designs):
        sel=[r for r in grids if r['design']==d]
        axs[1].plot(col(sel,'nCells')/1000,col(sel,'card_cfm'),label=d,color=pal[j],
                    marker=['o','s','+'][j],mfc='white',ls='--' if j==2 else '-')
    axs[0].set(xlabel='导风罩总压损失  (Pa)',ylabel='相对 V5 有效流量变化  (%)')
    axs[1].set(xlabel='单元数  (千)',ylabel='有效流量  (CFM)')
    for ax in axs:
        ax.grid(alpha=.2)
        ax.legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.2))
    save(fig,'search')


if __name__=='__main__':
    preview=len(sys.argv)>1
    keys=sys.argv[1:] if preview else [r['case'] for r in series('baseline/nominal')]
    if preview:
        DEST=STORE/'preview'
        DEST.mkdir(exist_ok=True)
    with PdfPages(DEST/'T10_CFD.pdf') as pdf:
        if not preview:
            summary_plots()
            curves()
            line_figure()
        fields=[load(k) for k in keys]
        if preview:
            designs=[k.replace('-lam',' (laminar)') for k in keys]
        slices(fields)
        streamlines(fields)
