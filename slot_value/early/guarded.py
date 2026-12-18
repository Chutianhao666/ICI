"""Profile loss under two composite nulls. Calibration and evaluation kept disjoint."""
import numpy as np
from model import simulate, CASES, N0
from receiver import Bank,prepare,soft,channel
from study import write,evaluate

def guarded(b,o,end,pre):
    sr,r0=pre
    p=b.project(o.y[:,[2] if end==3 else [2,11],:].reshape(len(o.y),-1),N0)
    sp=p.s
    sp[~o.allow]=-np.inf
    sr=np.where(o.allow[:,:,None],sr,-np.inf)
    z=(sp+sr[:,:,None,:]).reshape(len(sp),-1)
    h=z.argmax(1)
    sj=z[np.arange(len(sp)),h]
    pm=sp.max((1,2,3))
    rm=sr.max((1,2))
    c=pm+rm-sj
    u=b.pick(p,h[:,None])
    u.detect=sj-rm-p.one
    return u,c,pm-p.one,rm-r0

def surprise(o,u):
    # Negative payload log likelihood up to a constant, normalized per resource.
    # Prefix symbols 0 and 1 never used in JD fitting.
    y=o.y[:,:2]
    return ((abs(y)**2).sum((1,2))/N0-soft(y,channel(u,[0,1]))[:,0])/144-np.log(4.)

def run(name,n,seed,banks,end):
    result=[]
    for start in range(0,n,64):
        o,t=simulate(name,min(64,n-start),seed+start)
        u,c,gp,gr=guarded(banks[end],o,end,prepare(banks[0],o))
        assert np.min(c)>-1e-7 and np.max(u.detect-gp)<1e-7
        if t.present:
            m=evaluate(o,t,u,end)
            ok,ber=m['ok'],m['future']
        else:
            ok,ber=np.zeros(len(c)),np.full(len(c),np.nan)
        result.append(np.stack([c,gp,gr,ok,ber,surprise(o,u)]))
    return np.concatenate(result,1)

def main():
    banks={0:Bank('R'),3:Bank('1'),12:Bank('2')}
    rows=[]
    for end in (3,12):
        _,gp,gr,_,_,_=run('null',4000,909001,banks,end)
        tp,tr=np.quantile([gp,gr],.99,axis=1,method='higher')
        tc,ts=np.quantile(run('base',2000,600001,banks,end)[[0,5]],.95,axis=1,method='higher')
        for name in CASES:
            if name in ['alias','speed','lowR','timing']:continue
            c,gp,gr,ok,ber,loss=run(name,1536,81103,banks,end)
            for variant,g in [('two_nulls',(gp-c>tp)&(gr-c>tr)),
                              ('soft_check',(gp-c>tp)&(gr-c>tr)&(loss<=ts)),
                              ('plus_C',(gp-c>tp)&(gr-c>tr)&(c<=tc))]:
                rows.append(dict(case=name,end=end,test=variant,n=len(g),tp=tp,tr=tr,tc=tc,ts=ts,
                                 n_accept=g.sum(),accept=g.mean(),ok_total=(g*ok).mean(),
                                 ok_given=ok[g].mean() if g.any() else '',
                                 future_given=ber[g].mean() if g.any() and np.isfinite(ber[0]) else '',
                                 c_median=np.median(c)))
    write('guard.csv',rows)
if __name__=='__main__':main()
