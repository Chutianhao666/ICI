"""Single-frame latency estimates for the five-symbol validation rule."""
from time import perf_counter_ns as now
import csv
import numpy as np
from types import SimpleNamespace
from consistency import prefix_scores, normalized_gain
from guarded import guarded
from model import END, simulate
from receiver import prepare
from study import write
from sweep import bank, TP, TR


def main():
    with open('normalized.csv') as f:
        limit = {r['method'][:-1]:float(r['threshold']) for r in csv.DictReader(f)
                 if r['case']=='base'}
    b, rb = bank('1'), bank('R')
    rng = np.random.default_rng(1791)
    rows = []
    for name in ['base','change']:
        o, _ = simulate(name,512,907711)
        elapsed = {m:[] for m in ('loss','direction','normalized')}
        for k in range(-32,512):
            j = k % 512
            obj = SimpleNamespace(r=o.r[j:j+1], rvar=o.rvar,
                                  y=o.y[j:j+1,:5], allow=o.allow[j:j+1])
            start = now()
            pre = prepare(rb,obj)
            middle = now()
            u,c,gp,gr = guarded(b,obj,3,pre)
            gate = bool(gp[0]-c[0]>TP and gr[0]-c[0]>TR)
            finish = now()
            for m in rng.permutation(['loss','direction','normalized']):
                begin = now()
                if m == 'normalized':
                    value = normalized_gain(prefix_scores(obj.y,u,only='direction'),u,5)
                else:
                    value = prefix_scores(obj.y,u,only=m)
                yes = gate and value[0] <= limit[m]
                check = now()
                if k >= 0:
                    elapsed[m].append(((middle-start)/1e3,(finish-middle)/1e3,
                                       (check-begin)/1e3,yes))
        for m,vals in elapsed.items():
            r,fit,score,yes=np.array(vals).T
            # Single processing stream. Only observation arrival overlaps computation.
            ready=np.maximum(np.maximum(r,END[2]*1e6)+fit,END[4]*1e6)+score
            serial=END[4]*1e6+r+fit+score
            on_time=ready<=END[11]*1e6
            rows.append(dict(case=name,method=m,n=len(vals),
                             pre_us=np.median(r),fit_us=np.median(fit),test_us=np.median(score),
                             ready50_us=np.median(ready),ready95_us=np.percentile(ready,95),
                             by_second=on_time.mean(),accepted_in_time=(on_time*yes).mean(),
                             serial_by_second=(serial<=END[11]*1e6).mean()))
    write('prefix_time.csv',rows)


if __name__ == '__main__':
    main()
