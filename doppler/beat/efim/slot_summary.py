"""Check pairings, compute per-window bootstrap intervals, and plot delay errors."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
masks=['0246','0146','0136','0123']
def read(name,n):
    x=pd.read_csv(root/(name+'.csv'),dtype={'slots':str})
    assert len(x)==n and not x.isna().any().any()
    return x
def rms(e):
    return np.sqrt(np.mean(e**2,axis=-1))
rows=[]
def audit(x,name,keys):
    x=x.sort_values('trial')
    ref=x[x.slots=='0246'].sort_values('trial')
    assert ref.trial.tolist()==list(range(1,401))
    ix=np.random.default_rng(17238).integers(400,size=(5000,400))
    for s in masks:
        a=x[x.slots==s].sort_values('trial')
        for k in ['trial','truth_ns','abs_hz','drift_db']:
            if k in ref:
                np.testing.assert_array_equal(ref[k],a[k])
        for key in keys:
            e=(a[key]-a.truth_ns).to_numpy()
            r=(ref[key]-ref.truth_ns).to_numpy()
            lo,hi=np.percentile(rms(r[ix])-rms(e[ix]),[2.5,97.5])
            rows.append([name,s,key,len(e),rms(e),e.mean(),np.median(abs(e)),np.quantile(abs(e),.95),sum(abs(e)>30),rms(r)-rms(e),lo,hi])
for i in range(2):
    grid=read(f'slot_mc_{i}',[32000,14000][i])
    fg=read(f'slot_full_{i}',1600)
    a=fg.merge(grid,on=['slots','hz','trial','truth_ns'],validate='one_to_one')
    assert len(a)==1600 and (a.hz==500).all()
    audit(a,['constant','slope4'][i],['estimate_ns','full','fit','power','power_fit'])
h=read('slot_holdout',3200)
for i in [1,2]:
    audit(h[h.band==i],['near','low'][i-1],['full','fit'])
z=pd.DataFrame(rows,columns='scenario slots estimator n rmse_ns bias_ns median_abs_ns q95_abs_ns misses30 gain_ns lo95 hi95'.split())
z.to_csv(root/'slot_summary.csv',index=False,float_format='%.9g')
print(z[z.estimator=='fit'].round(3).to_string(index=False))
print('Iteration cap count, holdout:',(h.it==40).sum())
fig,axes=plt.subplots(1,2,figsize=(9,3.25),layout='constrained')
labels=['0246','0146','0136','0123']
for ax,tag,title in zip(axes,['near','low'],['475-525 Hz','100-450 Hz']):
    b=z[(z.scenario==tag)&(z.estimator=='fit')].set_index('slots').loc[labels]
    bars=ax.bar(labels,b.rmse_ns,color=['#b84823','#06796e','#06796e','#526e90'],width=.63)
    ax.bar_label(bars,fmt='%.2f',padding=3)
    ax.set_ylim(0,1.23*z[(z.scenario.isin(['near','low']))&(z.estimator=='fit')].rmse_ns.max())
    ax.set_title(title)
    ax.set_xlabel('Active slot indices')
    ax.spines[['right','top']].set_visible(False)
    ax.set_axisbelow(True);ax.grid(axis='y',alpha=.22)
axes[0].set_ylabel('Delay RMSE (ns)')
fig.savefig(root/'slot_holdout.png',dpi=190)
