"""Independent five-symbol validation. Do not reuse the exploratory calibration."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from study import write
from sweep import trial, calibrate, summarize

# Only the acceptance test is updated at symbol 4. Estimated path parameters
# are still fitted on the preamble and symbol 2. Other symbols remain held out.
PREFIX = (5,)
TESTS = [('base', None), ('change', None), ('birth', None), ('loss', None),
         ('base', 200), ('base', 400), ('base', 600), ('base', 900),
         ('weak', None), ('weak', 400), ('weak', 900)]


def repeat(job):
    name, jump, limits = job
    raw = trial(name, jump, 2048, 417501, ends=PREFIX)
    out = []
    for regime, q in limits.items():
        if regime != 'base' and name != regime:
            continue
        rows = summarize(name, jump, raw, q, ends=PREFIX)
        for r in rows:
            r['calibration'] = regime
            r['ci_low'] = r['delta']-1.96*r['se']
            r['ci_high'] = r['delta']+1.96*r['se']
        out.extend(rows)
    return out


def main():
    limits = {}
    for regime in ('base', 'weak'):
        cal = trial(regime, None, 3072, 511201, False, ends=PREFIX)
        limits[regime] = calibrate(cal, ends=PREFIX)
    with ProcessPoolExecutor(max_workers=3) as pool:
        groups = pool.map(repeat, [(name,j,limits) for name,j in TESTS])
        write('confirmation.csv', [r for group in groups for r in group])


if __name__ == '__main__':
    main()
