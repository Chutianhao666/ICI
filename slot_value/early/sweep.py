"""Calibrate with shared paths, then evaluate unseen pairs with the same rules."""
import argparse
from functools import lru_cache
from pathlib import Path
import numpy as np
from model import simulate, END
from receiver import Bank, prepare, solve
from guarded import guarded
from consistency import prefix_scores, normalized_gain
from study import write, evaluate

ENDS = (3, 4, 5, 7, 9, 11)
METHODS = ('loss', 'direction')
# The two single-path thresholds from guard.csv for end=3. The inequalities
# remain meaningful in other scenarios, but the false alarm level can change.
TP, TR = 5.597229123093484, 6.267003283028771
SHIFTS = (0, 50, 100, 200, 400, 600, 900, 1200)
CASES = [('base', None), ('change', None), ('birth', None), ('loss', None),
         ('timing', None), ('drift', None), ('weak', None),
         ('weak', 400), ('weak', 900), ('short', None), ('short', 400)] + [
             ('base', j) for j in SHIFTS]


@lru_cache(None)
def bank(kind):
    return Bank(kind)


def trial(name, jump, n, seed, fallback=True, ends=ENDS):
    batches = []
    for start in range(0, n, 64):
        o, t = simulate(name, min(64, n-start), seed+start, jump_hz=jump)
        u, c, gp, gr = guarded(bank('1'), o, 3, prepare(bank('R'), o))
        valid = (gp-c > TP) & (gr-c > TR)
        vals = dict(gate=valid, jump=np.abs(t.v-t.vr), c=c)
        for e in ends:
            loss, score = prefix_scores(o.y[:, :e], u)
            vals[f'loss{e}'] = loss
            vals[f'direction{e}'] = score
            vals[f'normalized{e}'] = normalized_gain(score, u, e)
        if fallback and t.present:
            # Matched tail data. Do not use the two held-out symbols to choose.
            w = solve(bank('2'), o, 'Q7', 12)
            a = evaluate(o, t, u, 3)
            b = evaluate(o, t, w, 12)
            vals.update(ok=a['ok'], tail=a['tail'], wait=b['tail'], wait_ok=b['ok'])
        batches.append(vals)
    return {k:np.concatenate([b[k] for b in batches]) for k in batches[0]}


def calibrate(raw, keep=.95, ends=ENDS):
    # Split calibration threshold on all stable trials, including gate failures.
    k = int(np.ceil(keep*(len(raw['gate'])+1)))
    limits = {}
    for e in ends:
        for m in METHODS:
            v = raw[f'{m}{e}'][raw['gate']]
            if k > len(v):
                raise ValueError("The prerequisite test already rejects too many frames")
            limits[m, e] = np.partition(v, k-1)[k-1]
    return limits


def summarize(name, jump, raw, limits, ends=ENDS):
    out = []
    for e in ends:
        base = raw['gate']
        ref = base & (raw[f'loss{e}'] <= limits['loss', e])
        for m in METHODS:
            yes = base & (raw[f'{m}{e}'] <= limits[m, e])
            n = len(yes)
            diff = yes.astype(float)-ref
            row = dict(case=name, jump_hz='random' if jump is None else jump,
                       end=e, cutoff_us=round(END[e-1]*1e6, 3), method=m,
                       threshold=limits[m,e], n=n, accepted=yes.sum(),
                       gate=base.mean(), accept=yes.mean(), delta=diff.mean(),
                       se=diff.std(ddof=1)/np.sqrt(n))
            if 'tail' in raw:
                tail = np.where(yes, raw['tail'], raw['wait'])
                row.update(ok_early=np.mean(raw['ok'] & yes),
                           ok_if_accepted=raw['ok'][yes].mean() if yes.any() else '',
                           ok_with_wait=np.where(yes,raw['ok'],raw['wait_ok']).mean(),
                           tail_strategy=tail.mean(), tail_always=raw['tail'].mean(),
                           tail_wait=raw['wait'].mean())
            out.append(row)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cal', type=int, default=2400)
    ap.add_argument('--n', type=int, default=1536)
    ap.add_argument('--seed', type=int, default=188013)
    ap.add_argument('--output', type=Path, default=Path('consistency.csv'))
    ap.add_argument('--quick', action='store_true')
    args = ap.parse_args()
    if args.quick:
        args.cal, args.n = 256, 128
        if args.output == Path('consistency.csv'):
            args.output = Path('quick.csv')
    limits = calibrate(trial('base',None,args.cal,280003,False))
    rows = []
    for name, j in CASES:
        raw = trial(name,j,args.n,args.seed)
        rows.extend(summarize(name,j,raw,limits))
        print(name,j,'done',flush=True)
    write(args.output, rows)


if __name__ == '__main__':
    main()
