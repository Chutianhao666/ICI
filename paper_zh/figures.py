"""Reproduce the figures and paired statistics from the public simulation logs."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
src=out.parent/'doppler/beat/efim'
mpl.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':10,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#72808a',
 'axes.labelcolor':'#172f44','axes.titleweight':'bold','axes.titlepad':9,
 'axes.unicode_minus':False,'legend.frameon':False,'axes.axisbelow':True})
colors=['#b44824','#006c71','#375797']
masks=['0246','0146','0123']
def time(s):
    base=(np.cumsum(256+np.r_[22, np.full(13,18)])-128.5)[[2,11]]/7.68e6
    t=(np.array(list(map(int,s)))[:,None]*.0005+base).ravel()
    return t-(t[0]+t[-1])/2

def bound(s,tau):
    t=np.repeat(time(s),36)
    z=-2j*np.pi*1e-9*np.tile(np.arange(-35,36,2)*3e4,8)
    v=np.exp(z*tau-2j*np.pi*1000*t)
    r=-v*10**(-8.7/20)
    y=1+r
    mat=np.column_stack([np.ones(len(t)),np.full(len(t),1j),v,1j*v,
        2j*np.pi*t*r,z*y,1j*y[:,None]*np.repeat(np.eye(8)[:,1:],36,axis=0)])
    a=np.r_[mat.real,mat.imag]
    a/=np.linalg.norm(a,axis=0)
    u,h,_=np.linalg.svd(a,full_matrices=False)
    u=u[:,h>h[0]*1e-11]
    b=np.r_[(z*r).real,(z*r).imag]
    return np.sqrt(10**-1.5/2)/np.linalg.norm(b-u@(u.T@b))

def read(file):
    return pd.read_csv(src/(file+'.csv'),dtype={'slots':str})
def save(fig,name):
    fig.tight_layout(pad=.75,w_pad=2)
    fig.savefig(out/(name+'.png'),dpi=320)
    plt.close(fig)

fig,(a,b)=plt.subplots(1,2,figsize=(7.3,2.92),gridspec_kw={'width_ratios':[.92,1.25]})
angle=np.linspace(0,2*np.pi,400)
a.plot(np.cos(angle),np.sin(angle),color='#a6b3be')
a.axhline(0,color='#d2dbe2');a.axvline(0,color='#d2dbe2')
a.set_aspect('equal');a.axis('off')
a.set(xlim=(-1.4,1.4),ylim=(-1.41,1.41))
a.set_title('（a）两种布局的相量重数',fontsize=10.5)
for i,s in enumerate(masks[:2]):
    q=-np.exp(-2j*np.pi*1000*time(s))
    q,n=np.unique(q.round(6),return_counts=True)
    for p,m in zip(q,n):
        a.scatter(p.real,p.imag,s=90 if not i else 32,marker=['o','D'][i],
                  facecolors=['none',colors[1]][i],edgecolors=colors[i],lw=1.6)
        a.text(p.real*1.31,p.imag*1.31,'×'+str(m),color=colors[i],ha='center',va='center',
               fontsize=9,transform=mpl.transforms.offset_copy(a.transData,fig,x=0,y=(5 if not i else -5) if p.real>0 else 0,units='points'))
for i,s in enumerate(masks[:2]):
    a.text(0,.16-.32*i,['○ 0246','◆ 0146'][i],ha='center',va='center',color=colors[i],fontsize=9,bbox=dict(facecolor='white',edgecolor='none',pad=1))
taus=np.geomspace(.1,300,140)
for i,s in enumerate(masks):
    crb=[bound(s,t) for t in taus]
    b.loglog(taus,crb,['-','--',':'][i],color=colors[i],label=s,lw=2)
    print(s,'bound ns at .1, 100:',crb[0],bound(s,100))
b.set_xticks([.1,1,10,100,300],['0.1','1','10','100','300'])
b.set_yticks([5,10,30,100,300,1000,3000,10000,30000])
b.yaxis.set_major_formatter(ScalarFormatter())
b.set_title('（b）时延标准差下界',fontsize=10.5)
b.set(xlabel='相对时延（ns）',ylabel='标准差下界（ns）')
b.grid(color='#e2e8ed');b.legend(loc='upper right',fontsize=9)
save(fig,'information')

fig,(a,b)=plt.subplots(1,2,figsize=(7.3,2.9))
prior=read('rail_prior').query('case_id==6')
for i,s in enumerate(masks):
    dat=prior[prior.slots==s].sort_values('trial')
    assert np.array_equal(dat.trial,np.arange(1,201))
    e=abs(dat.tau_prior.to_numpy()-100)
    if i==0: ref=e
    ix=np.random.default_rng(72138).integers(200,size=(5000,200))
    rms=lambda x: np.sqrt(np.mean(x**2,axis=-1))
    print(s,rms(e),np.percentile(rms(ref[ix])-rms(e[ix]),[2.5,97.5]),sum(e>30))
    a.step(np.r_[0,np.sort(e),max(32,e.max())],np.r_[np.arange(201)/200,1],where='post',color=colors[i],
        label=s,lw=1.6,ls=['-','--',':'][i])
a.set(xlabel='绝对时延误差（ns）',ylabel='经验累积概率',xlim=(0,32),ylim=(0,1.03))
a.set_title('（a）2.1 GHz，频差 −1000 Hz',fontsize=10.5)
a.grid(color='#e2e8ed');a.legend(loc='lower right',fontsize=9)
res=read('slot_summary').query('estimator=="fit"')
b.axvline(0,color='#84909f',ls='--',lw=1)
for i,sc in enumerate(['near','low']):
    part=res[res.scenario==sc].set_index('slots').loc[['0146','0136','0123']]
    val=part.gain_ns.to_numpy()
    b.errorbar(val,np.arange(3)[::-1]+.13-.26*i,xerr=np.array([val-part.lo95,part.hi95-val]),
        fmt=['o','s'][i],color=colors[i+1],label=['475–525 Hz','100–450 Hz'][i],capsize=3,ms=5)
b.set_yticks([2,1,0],['0146','0136','0123'])
b.set(xlabel='相对 0246 的 RMSE 降幅（ns）',ylim=(-.92,2.48),xlim=(-2,9))
b.set_title('（b）900 MHz，按频差绝对值分组',fontsize=10.5)
b.grid(axis='x',color='#e2e8ed');b.legend(loc='lower center',ncol=2,fontsize=8.5,columnspacing=.8,handletextpad=.2)
save(fig,'errors')
