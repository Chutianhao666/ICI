from pathlib import Path
import numpy as np,pandas as pd,sys
base=Path(sys.argv[1]);out=[]
for k in (14,5,7,8,9,6):
 d=pd.read_csv(base/f'fits{k}.csv').set_index('trial').join(pd.read_csv(base/f'near{k}.csv').set_index('trial')[['timing']])
 th=pd.read_csv(base/'fits1.csv').query("method=='free'").prach_test.quantile(.99,interpolation='higher')
 for name in ['original','one','free','free_gate']:
  sub=d[d.method==('free' if name=='free_gate' else name)].copy()
  if name=='free_gate':
   q=sub.prach_test<=th;sub.loc[q]=d[d.method=='one'].loc[q]
  # Use earliest fitted arrival, not recovered wave alignment.
  e=(sub.d1-sub.timing)*1e9/5.12e6
  for scs in [15,30]:
   step=1e9*16/(30.72e6*(scs/15))
   p=np.minimum(e.abs()/step,1)
   out.append([k,name,scs,len(e),e.abs().mean(),np.sqrt((e**2).mean()),step,p.mean(),np.sqrt(step**2/12+(e**2).mean()),(e.abs()>step/2).mean()])
pd.DataFrame(out,columns='id method scs_kHz n mae_ns rmse_ns step_ns p_change residual_rms_ns over_half'.split()).to_csv('ta.csv',index=False,float_format='%.7g')
