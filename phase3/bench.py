"""Frozen-seed comparisons. All inputs are artificial, including rankings."""
from dataclasses import asdict
from pathlib import Path
import csv
import json
import random
import time
import tracemalloc
from .paths import Search, Limit
from .smt import Check, Unknown
from phase2.policy import Solver

ROOT = Path(__file__).parent/'results'


def cases():
    rng = random.Random(31129)
    for n in (3,4,5,6,7,8,9,10,12,16,24,32,48,64,96):
        for kind in ('blocks','dense','sparse'):
            for rep in range(9):
                a = rng.sample(range(n),n)
                orders = [a]
                for _ in range(2):
                    row = a.copy()
                    if kind == 'sparse':
                        for j in range(0,n-1,2):
                            if rng.random()<.5:
                                row[j],row[j+1] = row[j+1],row[j]
                    elif kind == 'blocks':
                        for j in range(0,n,4):
                            block = row[j:j+4]
                            row[j:j+4] = rng.sample(block,len(block))
                    else:
                        rng.shuffle(row)
                    orders.append(row)
                lo, hi = [0], [0]
                for _ in range(n-1):
                    w = (1,2,4,8,16,4,8,8,4)[rep]
                    if rep in (3,5):
                        w = rng.choice([1,2,4,8])
                    l = rng.randrange(-5,5) if rep not in (6,7) else -4
                    lo.append(l)
                    hi.append(l+w)
                yield dict(n=n,kind=kind,rep=rep,orders=orders,lo=lo,hi=hi)


def solve(case):
    n = case['n']
    inp = (case['orders'],case['lo'],case['hi'])
    row = {k:case[k] for k in ('n','kind','rep')}
    # Peak memory and CPU are instrumented jointly for the path solver.
    tracemalloc.start()
    start = time.process_time_ns()
    s = Search(*inp, states=20000, nodes=128)
    try:
        row['path'] = s.classify()
    except Limit as exc:
        row['path'] = str(exc)
    row['cpu_ns'] = time.process_time_ns()-start
    row['peak_bytes'] = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    row.update(asdict(s.work))
    row.update(native='', smt='', cuts='', checked_candidates=0, smt_cpu_ns='')
    if n > 10:
        return row
    native = Solver(inp[0])
    row['native'] = native.status(*inp[1:],-1)
    if isinstance(row['path'],int) and row['path'] != row['native']:
        raise ValueError((case,row))
    if n > 8 and case['rep'] not in (0,3,6):
        return row
    start = time.process_time_ns()
    alt = Check(*inp)
    try:
        row['smt'] = alt.classify()
        if row['smt'] != row['native']:
            raise ValueError((case,row))
        if n <= 5:
            for i in range(len(inp[0])):
                if alt.current(i) != s.current(i):
                    raise ValueError(('current',case,i))
                if (alt.possible(i) is None) != (s.possible(i) is None):
                    raise ValueError(('possible',case,i))
                row['checked_candidates'] += 1
    except Unknown as exc:
        row['unknown'] = str(exc)
        if row['smt'] == '':
            row['smt'] = 'unknown'
    row['cuts'] = alt.cuts
    row['smt_cpu_ns'] = time.process_time_ns()-start
    return row


def main():
    from multiprocessing import Pool
    items = list(cases())
    with (ROOT/'instances.jsonl').open('w') as f:
        for item in items:
            print(json.dumps(item,separators=(',',':')),file=f)
    with Pool(3) as pool, (ROOT/'bench.csv').open('w') as f:
        for k, row in enumerate(pool.imap(solve,items)):
            if k == 0:
                writer = csv.DictWriter(f,fieldnames=list(row)+(['unknown'] if 'unknown' not in row else []),lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            if (k+1)%27 == 0:
                f.flush()
                print(k+1,row['n'],flush=True)


if __name__ == '__main__':
    main()
