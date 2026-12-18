"""Recreate simulation, per-frame paired comparisons, and pilot-only detection."""
import sys
import csv
from collections import defaultdict
import numpy as np
from model import CASES, simulate, PIL
from receiver import Bank, solve, prepare, channel

def methods(end):
    return (['diag'] if end==12 else [])+['I','J','JD','Q7']+(['Qall'] if end==3 else [])

def evaluate(o,t,u,end):
    v=u.v.ravel()
    f=u.f.ravel()
    d=u.d.ravel()
    dv=abs(v-t.v)
    dd=abs(d-t.d)
    first=abs(f-t.f)
    second=abs(f+v-t.f-t.v)
    def ber(ix):
        w=o.y[:,ix]*channel(u,ix)[:,0].conj()
        x=t.x[:,ix]
        return ((w.real*x.real<0).mean((1,2))+(w.imag*x.imag<0).mean((1,2)))*.5
    return dict(dv=dv,dd=dd,first=first,second=second,
                freq=dv<=100,ok=(dv<=100)&(dd<=50)&(first<=100)&(second<=100),
                tight=(dv<=50)&(dd<=25)&(first<=50)&(second<=50),
                future=ber([i for i in range(end,14) if i not in PIL]),
                tail=ber([12,13]),detect=u.detect)

def write(path,rows):
    with open(path,'w',newline='') as file:
        w=csv.DictWriter(file,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def collect(name,n,seed,banks):
    rows=defaultdict(lambda:defaultdict(list))
    for start in range(0,n,64):
        o,t=simulate(name,min(n-start,64),seed+start)
        pre=prepare(banks['R'],o)
        for end in [3,7,12]:
            for m in methods(end):
                if end==7 and m not in ('Q7',):continue
                if not t.present and m.startswith('Q'):continue
                b=banks['diag' if m=='diag' else '2' if end==12 else '1']
                u=solve(b,o,m,end,pre)
                metrics=evaluate(o,t,u,end) if t.present else dict(detect=u.detect)
                for key,val in metrics.items():
                    rows[end,m][key].append(val)
    return {i:{k:np.concatenate(v) for k,v in data.items()} for i,data in rows.items()}

def main(group,n,seed,folder):
    banks={k:Bank(k) for k in ['R','1','2','diag']}
    cal=collect('null',4000,909001,banks)
    thresholds={i:np.quantile(v['detect'],.99,method='higher') for i,v in cal.items()}
    rows=[]
    pairs=[]
    for name in list(CASES)[group::4]:
        res=collect(name,n,seed,banks)
        print(name,flush=True)
        for (end,m),v in res.items():
            row=dict(case=name,end=end,method=m,n=n)
            for key,op in [('dv',np.median),('dd',np.median),('first',np.median),
                           ('second',np.median),('freq',np.mean),('ok',np.mean),
                           ('tight',np.mean),('future',np.mean),('tail',np.mean)]:
                row[key]=op(v[key]) if key in v else ''
            # Presence tests require no payload. Stress and speed have different
            # search supports, so do not apply nominal thresholds there.
            row.update(threshold='',declared='',detected_ok='')
            if (end,m) in thresholds and name not in ['speed','alias','timing','lowR']:
                de=v['detect']>thresholds[end,m]
                row.update(threshold=thresholds[end,m],declared=np.mean(de),
                           detected_ok=np.mean(de&v['ok']) if 'ok' in v else '')
            rows.append(row)
        for i,j in [((3,'JD'),(3,'I')),((3,'JD'),(3,'Qall')),((3,'JD'),(3,'Q7')),
                    ((3,'JD'),(7,'Q7')),((3,'JD'),(12,'Q7')),((12,'JD'),(12,'I')),
                    ((12,'JD'),(12,'Q7')),((12,'I'),(12,'diag')),((3,'JD'),(3,'J'))]:
            if i not in res or j not in res or 'ok' not in res[i]:continue
            for k in ['ok','tight','freq','tail','future']:
                if k=='future' and i[0]!=j[0]:continue
                diff=res[i][k].astype(float)-res[j][k].astype(float)
                se=np.std(diff,ddof=1)/np.sqrt(n)
                pairs.append(dict(case=name,end1=i[0],method1=i[1],end2=j[0],method2=j[1],
                                  metric=k,delta=diff.mean(),se=se,lo=diff.mean()-1.96*se,hi=diff.mean()+1.96*se))
    write(f'{folder}/main{group}.csv',rows)
    write(f'{folder}/pairs{group}.csv',pairs)
if __name__=='__main__':
    main(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
