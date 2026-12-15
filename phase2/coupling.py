"""Descriptive finite-seed sensitivity inspired by coupled-harm-bo."""
import gzip
import json
from collections import defaultdict
import numpy as np
from scipy.optimize import linear_sum_assignment
from .analysis import R, save


def bounds(x, y):
    """Extrema under all couplings of two empirical uniform marginals."""
    loss = np.greater.outer(x, y).astype(int)
    return dict(paired=loss.diagonal().mean(), independent=loss.mean(),
                minimum=loss[linear_sum_assignment(loss)].mean(),
                maximum=loss[linear_sum_assignment(loss, maximize=True)].mean())


def main():
    data = defaultdict(dict)
    with gzip.open(R/'external.jsonl.gz') as stream:
        for line in stream:
            r = json.loads(line)
            if r['credit'] and r['prices'] == [0, 1, 3, 9]:
                data[r['name'], r['policy']][r['seed']] = r['cost']
    rows = []
    for control in ('shuffle', 'blind', 'direct'):
        for name in sorted({k for k, _ in data}):
            x, y = ([data[name, p][i] for i in range(20)] for p in ('gp', control))
            rows.append(dict(name=name, control=control, **bounds(x, y)))
        print(control, {k:round(float(np.mean([r[k] for r in rows if r['control']==control])),6)
                        for k in ('minimum','paired','independent','maximum')})
    save('coupling.csv', rows)


if __name__ == '__main__':
    main()
