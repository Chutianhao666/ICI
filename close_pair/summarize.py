import numpy as np,pandas as pd
from pathlib import Path
root=Path(__file__).resolve().parent
read=lambda name:pd.read_csv(root/(name+'.csv'))
quant=lambda x:x.quantile(.99,interpolation='higher')
threshold=quant(read('fits1').query("method=='free'").prach_test)
print('thresholds PRACH pilot15 pilot5',threshold,quant(read('near1').test_stat),quant(read('near12').test_stat))
false=[]
for k in [2,13]:
    u=read(f'near{k}')
    h=quant(read(f'near{k-1}').test_stat)
    false.append([k,'pilot',h,len(u),sum((u.test_stat>h)&(u.ghat>1)&(u.ghat<1500))])
    false.append([k,'bounded',h,len(u),sum((u.test_stat>h)&u.ghat.between(20,820))])
    if k==2:
        for name,d in read('fits2').groupby('method'):
            if name in ['original','relaxed']:false.append([k,name,np.nan,len(d),sum(d.paths==2)])
            if name=='free':false.append([k,'free_gate',threshold,len(d),sum(d.prach_test>threshold)])
fa=pd.DataFrame(false,columns='id method threshold n false'.split())
fa.to_csv(root/'false.csv',index=False);print(fa)
db=lambda x:10*np.log10(x.mean())
rms=lambda x:np.sqrt((x*x).mean())
def metrics(d):
    te=np.maximum(d.early_ns.abs(),d.late_ns.abs())
    fe=np.maximum(d.early_hz.abs(),d.late_hz.abs())
    return dict(D10=te<=10,D20=te<=20,D30=te<=30,D48=te<=1e9/5.12e6/4,J=(te<=20)&(fe<=25),gap20=(d.late_ns-d.early_ns).abs()<=20)
rows=[];rescue=[];conf=[];rng=np.random.default_rng(45215)
for k in [*range(3,12),14,15]:
    groups={m:d.set_index('trial').sort_index() for m,d in read(f'rec{k}').groupby('method')}
    s=groups['free'].copy();a=s.score<=threshold;s.loc[a]=groups['one'].loc[a]
    groups['free_gate']=s
    t=read(f'near{k}').set_index('trial')
    s=groups['pilot'].copy();a=~t.ghat.between(20,820);s.loc[a]=groups['one'].loc[a]
    groups['bounded']=s
    if (root/f'ab{k}.csv').exists():
        for m,d in read(f'ab{k}').groupby('method'):groups[m]=d.set_index('trial').sort_index()
    out={}
    for m,d in groups.items():
        assert d.index.equals(groups['one'].index)
        n=len(d);u=metrics(d);out[m]=u
        row=dict(id=k,method=m,n=n,**{p:int(v.sum()) for p,v in u.items()},nonconverged=sum(d.ok==0))
        if 'paths' in d:
            assert d.cg.eq(0).all()
            row.update(two=sum(d.paths==2),J_power=sum(u['J']&(d.power_db.abs()<=3)),wave_dB=db(d.wave_nmse),signal_dB=db(d.clean_nmse),
                       align_Hz=rms(d.align_hz),align_ns=rms(d.align_ns),median_echo_nmse_dB=10*np.log10(d.h2_nmse.median()) if d.paths.max()>1 else np.nan)
        rows.append(row)
    misses=groups['original'].paths==1
    for m in ['free','free_gate','pilot']:
        rescue.append([k,m,sum(misses),sum(misses&out[m]['D20']),sum(misses&out[m]['J'])])
    idx=rng.integers(n,size=(5000,n))
    for m in ['original','free','free_gate']:
        for p in ['D20','J','wave_dB']:
            if p=='wave_dB':
                ratio=lambda g:groups[g].wave_nmse.to_numpy()[idx].mean(1)
                z=10*np.log10(ratio('pilot')/ratio(m))
            else:z=(out['pilot'][p].astype(float)-out[m][p]).to_numpy()[idx].mean(1)*100
            conf.append([k,m,p,*np.quantile(z,[.025,.975])])
t=pd.DataFrame(rows);t.to_csv(root/'summary.csv',index=False,float_format='%.7g')
r=pd.DataFrame(rescue,columns='id method missed rescued_D20 rescued_J'.split());r.to_csv(root/'rescue.csv',index=False)
pd.DataFrame(conf,columns='id reference metric low high'.split()).to_csv(root/'intervals.csv',index=False,float_format='%.6g')
print(t.query('id in (14,5)').round(3).to_string(index=False))
print(r.query('id in (14,5)').to_string(index=False))
