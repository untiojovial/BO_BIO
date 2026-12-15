"""Exploratory warm serial CPU measurements on the frozen external panels."""
import csv
import hashlib
import time
from pathlib import Path
import numpy as np
from .policy import POLICIES, MAIN, Panel, Oracle, play
from .reference import external


def main():
    data = external()
    # Initialize shared objects outside the timer. Construct each panel anew.
    Panel(next(iter(data.values()))[0])
    rows = []
    rng = np.random.default_rng(42)
    for seed in range(5):
        for name, (X, y) in data.items():
            key = int.from_bytes(hashlib.sha256(f'v2/{name}/{seed}'.encode()).digest()[:8], 'big')
            for kind in rng.permutation(POLICIES):
                t = time.process_time_ns()
                panel = Panel(X)
                o = Oracle(y)
                start = time.process_time_ns()
                steps, decision, _ = play(panel, o.buy, kind, key, MAIN, True)
                end = time.process_time_ns()
                rows.append(dict(name=name, seed=seed, policy=kind, queries=len(steps),
                                 cost=o.total, decision=decision, setup_ns=start-t, replay_ns=end-start))
    out = Path(__file__).parent / 'results' / 'timing.csv'
    with out.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for k in POLICIES:
        duration = [(r['setup_ns']+r['replay_ns'])/1e6 for r in rows if r['policy']==k]
        print(k, 'median / p95 (ms)', np.quantile(duration, [.5, .95]))


if __name__ == '__main__':
    main()
