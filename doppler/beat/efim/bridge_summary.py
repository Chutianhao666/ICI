"""Paired differences, positive means lower RMSE with differential Doppler."""
import pandas as pd
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(root/(name+'.csv'),dtype={'slots':str})
def rms(x):
    return np.sqrt(np.mean(x**2,axis=-1))
main=pd.concat([read('bridge_'+s) for s in ['0246','0146','0123']])
keys=['slots','case_id','trial']
prior=read('rail_prior')
assert len(prior)==2400 and len(main)==6000
df=main.merge(prior,on=keys,how='left',validate='one_to_one')
assert df.tau_prior.notna().equals(df.case_id.between(4,7))
rows=[]
for (s,k),a in df.groupby(['slots','case_id']):
    assert sorted(a.trial)==list(range(1,201))
    b=np.random.default_rng(4189).integers(200,size=(5000,200))
    e=(a.tau_zero-a.gap).to_numpy()
    for m in ['zero','free','prior']:
        if m=='prior' and not (4<=k<=7): continue
        v=(a['tau_'+m]-a.gap).to_numpy()
        interval=np.percentile(rms(e[b])-rms(v[b]),[2.5,97.5])
        dop=(a['nu_'+m] if m!='zero' else 0)-a.nu
        rows.append([s,k,m,rms(v),rms(dop.to_numpy()),*interval,
                     np.mean(np.abs(v)>30) if k!=10 else np.nan,
                     np.mean(np.abs(dop)>100) if k!=10 else np.nan,
                     10*np.log10(a['nmse_'+m].mean()) if m!='prior' else np.nan,
                     (a['it_'+m]==40).sum()])
z=pd.DataFrame(rows,columns='slots case_id fit delay_rmse_ns doppler_rmse_hz gain_low_ns gain_high_ns rate_over30ns rate_over100hz nmse_db cap_count'.split())
z.to_csv(root/'bridge_summary.csv',index=False,float_format='%.10g')
print(z[(z.fit=='prior')|((z.slots=='0146')&(z.fit=='free'))].round(3).to_string(index=False))
