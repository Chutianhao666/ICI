import numpy as np,pandas as pd
def read(f):return pd.read_csv(f+'.csv')
def rms(a):return np.mean(a**2)**.5
g=read('geometry'); s=read('staggered'); m=read('mixed')
assert g.iloc[:,:5].equals(s.iloc[:,:5]) and g.iloc[:,:5].equals(m.iloc[:,:5])
thr=read('null').threshold[0]
g['b']=s.tau;g['c']=m.tau
rows=[]
for v,x in g.groupby('freq'):
 assert len(x)==300
 a,b,c,d=[(x[n]-x.truth).values for n in ['delay_raw','b','c','delay_diag']]
 ix=np.random.default_rng(1827).integers(0,len(x),(3000,len(x)))
 def ci(y):
  return np.percentile(np.sqrt((a[ix]**2).mean(1))-np.sqrt((y[ix]**2).mean(1)),[2.5,97.5])
 rows.append([v,*map(rms,[a,b,c,d]),(x.T_raw>thr).sum(),(abs(a)<=30).sum(),x.pilot_ici_over_noise.mean(),*ci(b),*ci(c),*ci(d)])
z=pd.DataFrame(rows,columns='Hz fixed symmetric mixed diagonal detected within30 iciN sym_lo sym_hi mix_lo mix_hi diag_lo diag_hi'.split())
print(z.round(4).to_string(index=False))
z.to_csv('schedule_summary.csv',index=False)
for v,x in read('local').groupby('nu'):
 a=x.tau-100;print(v,*(round(i,4) for i in [rms(a),a.mean(),x.sd_bound_ns.mean(),(x.it==40).sum(),x.boundary.sum()]))
print(read('check').max(),read('jacobian').max())
for f in ['timed','replication']:
 for k,x in read(f).groupby('method'):
  print(f,k,rms(x.init-x.truth),rms(x.final-x.truth),x.iterations.mean(),x.total_ms.median())
print(read('third').pivot(index='delay3',columns='power3',values='rmse_ns').round(2))
t=read('matched_crb')
for k,x in t[t.snr.eq(15)].groupby(['freq','schedule']):
 print(k,round(rms(x.sd_bound_ns),3),round(rms(x.gap-x.est_gap_ns),3))
r=read('receiver')
out=[]
for (nu,j),x in r.groupby(['nu','method']):
 assert len(x)==300
 err=x.fit_tau-100
 out.append([nu,j,rms(x.init_tau-100),rms(err),err.mean(),np.median(abs(err)),sum(abs(err)>30),sum(x.it==40)])
u=pd.DataFrame(out,columns='Hz method init_rmse rmse bias medianAE above30 it40'.split())
print(u.round(3).to_string(index=False))
u.to_csv('receiver_summary.csv',index=False)
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(9,2.95),layout='constrained')
for ax,low,hi in [(axes[0],400,600),(axes[1],900,1100)]:
 b=z[z.Hz.between(low,hi)]
 for k,l,c,mk in [('fixed','Fixed','#bb4820','o-'),('symmetric','Symmetric change','#006b63','s-'),('mixed','Second pilot moved','#527baf','^--')]:
  ax.plot(b.Hz,b[k],mk,label=l,ms=4,color=c)
 ax.set(xlabel='Absolute differential Doppler (Hz)',ylim=(4.5,10))
 ax.set_xticks(range(low,hi+1,50));ax.grid(alpha=.22)
axes[0].legend(frameon=False);axes[0].set(ylabel='Excess-delay RMSE (ns)')
fig.savefig('schedule.pdf');fig.savefig('schedule.png',dpi=200)
