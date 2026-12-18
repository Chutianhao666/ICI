"""Is exploiting the second waveform actually better than transferring a PRACH estimate?"""
import numpy as np
from model import simulate,V,D,F,N0,PIL
from receiver import Bank,prepare,solve
from study import evaluate,write

def transfer(bank,o,end,pre):
    sr,_=pre
    best=np.where(o.allow[:,:,None],sr,-np.inf).reshape(len(sr),-1).argmax(1)
    v,d=np.divmod(best,len(D))
    j=np.arange(len(v))
    p=bank.project(o.y[:,PIL[:1 if end==3 else 2]].reshape(len(v),-1),N0)
    f=p.s[j,v,:,d].argmax(1)
    h=(v*len(F)+f)*len(D)+d
    u=bank.pick(p,h[:,None])
    u.detect=None
    return u

def main():
    rb=Bank('R')
    banks={3:Bank('1'),12:Bank('2')}
    rows=[]
    for name in ['base','weak','short','timing','lowR','change','alias']:
        for end in banks:
            total=[]
            for start in range(0,1536,64):
                o,t=simulate(name,64,81103+start)
                pre=prepare(rb,o)
                hard=transfer(banks[end],o,end,pre)
                joint=solve(banks[end],o,'JD',end,pre)
                for est in [hard,joint]:
                    a=evaluate(o,t,est,end)
                    total.append(np.stack([a['ok'],a['freq'],(a['dd']<=50)&a['freq'],
                                           a['tight'],a['future'],a['tail'],a['dv']]))
            data=np.stack([np.concatenate(total[i::2],axis=1) for i in range(2)])
            for k,key in enumerate(['ok','freq','delay_freq','tight','future','tail']):
                diff=data[1,k]-data[0,k]
                rows.append(dict(case=name,end=end,metric=key,hard_dv_median=np.median(data[0,6]),hard=data[0,k].mean(),
                                 joint=data[1,k].mean(),difference=diff.mean(),se=diff.std(ddof=1)/np.sqrt(len(diff))))
    write('transfer.csv',rows)
if __name__=='__main__':main()
