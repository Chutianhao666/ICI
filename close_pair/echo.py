"""Weak echo reconstruction from the estimated *second* component.
No estimated second path means no cancellation. Noise is not in the target.
"""
import numpy as np,pandas as pd
from pathlib import Path
base=Path(__file__).resolve().parent
N=4096;fs=5.12e6;K=839;k=np.arange(K)-419
u=np.arange(K);t=(np.arange(N)-N/2)/fs
x=np.fft.fft(np.exp(-1j*np.pi*np.array([1,-1])[:,None]*u*(u+1)/K))
x=(x/abs(x)).sum(0);x/=np.linalg.norm(x)
def wave(d):
    z=np.zeros(N,complex)
    z[k]=x*np.exp(-2j*np.pi*k*d/N)
    return N*np.fft.ifft(z)
load=lambda name:pd.read_csv(base/(name+'.csv'))
th=load('fits1').query("method=='free'").prach_test.quantile(.99,interpolation='higher')
C=299792458;fc=2.1e9
out=[]
for j in [*range(3,12),14,15]:
    a=load(f'near{j}').set_index('trial')
    f=load(f'fits{j}')
    data=[]
    for trial,g in f.groupby('trial'):
        v=a.loc[trial];p=10**(v.db/10)
        h=np.exp(1j*np.array([v.phase21,v.phase22]))*np.sqrt(p/(1+p))*10**.25
        delta=np.hypot(v.bx-t*500/3.6,v.by)-np.hypot(v.bx,v.by)
        spin=np.exp(2j*np.pi*(v.osc*t-fc*delta/C))
        echo=(wave(v.timing+v.gap0*1e-9*fs)*spin)[:,None]*h
        vals={}
        for b in g.itertuples():
            loss=1.
            if b.paths==2:
                est=(wave(b.d2)*np.exp(2j*np.pi*b.f2*t))[:,None]*np.array([b.h21r+1j*b.h21i,b.h22r+1j*b.h22i])
                loss=np.sum(abs(est-echo)**2)/np.sum(abs(echo)**2)
            vals[b.method]=loss
        vals['free_gate']=vals['free'] if b.prach_test>th else 1.
        vals['bounded']=vals['pilot'] if 20<=v.ghat<=820 else 1.
        data.append(vals)
    for m,d in pd.DataFrame(data).items():
        out.append([j,m,len(d),sum(d<=.1),sum(d>1),*list(10*np.log10([d.median(),d.mean(),d.quantile(.9)]))])
res=pd.DataFrame(out,columns='id method n suppressed_10dB worse median_dB mean_dB q90_dB'.split())
res.to_csv(base/'echo.csv',index=False,float_format='%.6g')
print(res.query("id in (14,5,15)").round(2).to_string(index=False))
