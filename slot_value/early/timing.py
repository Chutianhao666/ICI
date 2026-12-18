"""Single-frame timing. Run on an otherwise idle machine with BLAS set to one thread."""
import gc
from time import perf_counter_ns
from types import SimpleNamespace as NS
import numpy as np
from model import END,simulate
from receiver import Bank,prepare,solve
from study import methods,write
from guarded import guarded,surprise
from extensive import exhaustive
from transfer import transfer

def main():
    rng=np.random.default_rng(3281)
    o,t0truth=simulate('base',512,890520)
    banks={k:Bank(k) for k in ['R','1','2','diag']}
    pairs=[(e,m) for e in [3,7,12] for m in methods(e) if e!=7 or m=='Q7']
    pairs.extend([(5,'Q7'),(3,'full'),(3,'fixed'),(3,'guard'),(3,'soft_check')])
    hits={p:[] for p in pairs}
    times={p:[] for p in pairs}
    pretime=[]
    gc.disable()
    for i in range(-30,512):
        j=i%512
        data=NS(r=o.r[j:j+1],rvar=o.rvar,y=o.y[j:j+1],allow=o.allow[j:j+1])
        t0=perf_counter_ns()
        pre=prepare(banks['R'],data)
        t1=perf_counter_ns()
        if i>=0:pretime.append((t1-t0)/1000)
        for k in rng.permutation(len(pairs)):
            end,m=pairs[k]
            b=banks['diag' if m=='diag' else '2' if end==12 else '1']
            t0=perf_counter_ns()
            accept=True
            if m=='full':
                u=exhaustive(b,data)
            elif m=='fixed':
                u=transfer(b,data,end,pre)
            elif m in ['guard','soft_check']:
                u,c,gp,gr=guarded(b,data,end,pre)
                accept=(gp[0]-c[0]>5.597229123093484 and gr[0]-c[0]>6.267003283028771)
                if m=='soft_check':accept=accept and surprise(data,u)[0]<=0.9132994070719975
            else:
                u=solve(b,data,m,end,pre)
            t1=perf_counter_ns()
            if i>=0:
                times[end,m].append((t1-t0)/1000)
                df=u.f.item()-t0truth.f[j]
                dv=u.v.item()-t0truth.v[j]
                hits[end,m].append(accept and abs(df)<=100 and abs(dv)<=100 and
                                   abs(df+dv)<=100 and abs(u.d.item()-t0truth.d[j])<=50)
    gc.enable()
    rows=[]
    for (end,m),elapsed in times.items():
        e=END[end-1]*1e6
        t=np.array(elapsed)
        r=np.array(pretime) if m in ['J','JD','fixed','guard','soft_check'] else np.zeros_like(t)
        ready=np.maximum(e,r)+t
        row=dict(end=end,method=m,ok=np.mean(hits[end,m]))
        for key,x in [('pre',r),('solve',t),('total',r+t),('ready',ready),('serial',e+r+t)]:
            for q in (50,95):
                row[key+str(q)]=round(np.percentile(x,q),2)
        for d in (500,END[11]*1e6,1000):
            row['by'+str(int(d))]=np.mean(ready<=d)
            row['ok_by'+str(int(d))]=np.mean((ready<=d)&hits[end,m])
            row['ok_serial'+str(int(d))]=np.mean(((e+r+t)<=d)&hits[end,m])
        rows.append(row)
        print(end,m,*[row[k] for k in ['pre50','solve50','total50','ready50','ready95','by500']])
    write('timing.csv',rows)
if __name__=='__main__':main()
