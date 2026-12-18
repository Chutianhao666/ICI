"""Expensive control. Score every feasible (v, f, delay) after pilot-only LS.
Processes known pilots and two earlier QPSK symbols, no hard labels or future samples.
"""
import sys
import numpy as np
from model import simulate, V,F,D,N0
from receiver import Bank,soft,channel,prepare,solve
from study import evaluate,write

def exhaustive(bank,o):
    proj=bank.project(o.y[:,2],N0)
    ids=np.argsort(~o.allow,axis=1)[:,:o.allow.sum(1).max()]
    block=len(F)*len(D)
    h=(ids[:,:,None]*block+np.arange(block)).reshape(len(ids),-1)
    proj.s[~o.allow]=-np.inf
    score=np.take_along_axis(proj.s.reshape(len(ids),-1),h,axis=1)
    for l in range(0,h.shape[1],120):
        sl=slice(l,l+120)
        u=bank.pick(proj,h[:,sl])
        score[:,sl]+=soft(o.y[:,:2],channel(u,[0,1]))
    u=bank.pick(proj,h[np.arange(len(ids)),score.argmax(1)][:,None])
    u.detect=None
    return u

def main(name,seed,n,folder):
    b=Bank('1')
    rb=Bank('R')
    results=[]
    for start in range(0,n,64):
        o,t=simulate(name,min(64,n-start),seed+start)
        p=prepare(rb,o)
        for m in ['full','JD','Q7']:
            u=exhaustive(b,o) if m=='full' else solve(b,o,m,3,p)
            a=evaluate(o,t,u,3)
            results.append(np.stack([a[k] for k in ['ok','tight','freq','future','tail']]))
    data=np.concatenate([np.stack(results[i:i+3]) for i in range(0,len(results),3)],axis=2)
    rows=[]
    for k,m in enumerate(['full','JD','Q7']):
        for i,metric in enumerate(['ok','tight','freq','future','tail']):
            d=data[k,i]-data[0,i]
            rows.append(dict(case=name,seed=seed,n=n,method=m,metric=metric,
                             value=data[k,i].mean(),vs_full=d.mean(),se=d.std(ddof=1)/np.sqrt(n)))
    write(f'{folder}/{name}.csv',rows)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
