"""One common cutoff per method, calibrated to cover both nominal stable models."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from study import write
from sweep import trial
from model import CASES as configs

# Factorial checks distinguish weaker power from larger delay. Only used here.
configs['near_weak'] = (350,50,100,-10.9,'same',0,0,0,20,1)
configs['far_strong'] = (350,50,282.813,-3.14,'same',0,0,0,20,1)

KEYS = ['loss5', 'direction5', 'normalized5']
CASES = [('base',None),('change',None),('base',200),('base',400),('base',600),
         ('base',900),('weak',None),('weak',200),('weak',400),('weak',600),
         ('weak',900),('timing',None),('short',None),('short',400),
         ('near_weak', None),('near_weak',400),('far_strong',None),('far_strong',400)]


def thresholds(name):
    cal = trial(name, None, 3072, 671009, False, (5,))
    k = int(np.ceil(.95*(len(cal['gate'])+1)))
    return np.array([np.sort(cal[key][cal['gate']])[k-1] for key in KEYS])


def evaluate(setting):
    name, jump, th = setting
    raw = trial(name, jump, 2048, 766103, True, (5,))
    accept = raw['gate'] & (np.stack([raw[key] for key in KEYS]) <= th[:,None])
    rows = []
    for key, limit, passed in zip(KEYS, th, accept):
        diff = passed.astype(float)-accept[1]
        tail = np.where(passed,raw['tail'],raw['wait'])
        se = diff.std(ddof=1)/np.sqrt(len(diff))
        rows.append(dict(case=name,jump_hz='random' if jump is None else jump,method=key,
                         threshold=limit,n=len(passed),accepted=passed.sum(),accept=passed.mean(),
                         delta_vs_direction=diff.mean(),se=se,lo=diff.mean()-1.96*se,
                         hi=diff.mean()+1.96*se,early_ok=(passed*raw['ok']).mean(),
                         tail=tail.mean(),tail_wait=raw['wait'].mean()))
    return rows


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        cutoff = np.max(list(pool.map(thresholds, ['base','weak'])),axis=0)
        results = pool.map(evaluate, [(name, jump, cutoff) for name,jump in CASES])
        write('normalized.csv',[r for batch in results for r in batch])
