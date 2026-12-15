"""Independent boundary proof of the singleton Pareto fronts, without C++."""
import csv
import json
from itertools import combinations
from .audit import prepare, winners, can_win
from .reference import external
from .external import HERE

ROOT = HERE / 'results'


def settled(table, levels):
    lo, hi = [0], [0]
    for z, k in zip(table['z'][1:], levels[1:], strict=True):
        if k:
            w = 2 ** (3 - k)
            l = z - z % w
            lo.append(l)
            hi.append(l + w)
        else:
            lo.append(-10**9)
            hi.append(10**9)
    # The true final cells are one admissible refinement. This determines
    # which type of certificate could possibly hold at partial precision.
    menu = table['menu']
    if table['full']:
        return bool(winners(menu, lo, hi))
    for a in menu:
        result = can_win(a, menu, lo, hi, [65536])
        if result is None:
            raise RuntimeError('unresolved verification')
        if result:
            return False
    return True


def check():
    panels = external()
    with (ROOT / 'frontier.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    if sorted(r['name'] for r in rows) != sorted(panels):
        raise ValueError('expected one vector per molecule')
    checked = 0
    totals = [0, 0, 0]
    for row in rows:
        name = row['name']
        table = prepare(*panels[name])
        n = len(table['z'])
        lv = list(map(int, row['levels']))
        if lv[0] != 3 or max(lv) > 3 or not settled(table, lv):
            raise ValueError(('invalid witness', name))
        for r, field in enumerate(('first', 'second', 'third'), 1):
            bound = int(row[field])
            totals[r - 1] += bound
            if sum(k >= r for k in lv) != bound:
                raise ValueError(('wrong count', name, r))
            if bound == 1:  # Mandatory anchor already reaches every rung.
                continue
            # Every state violating N_r >= bound is dominated by one of
            # these states. Sufficiency persists as levels increase.
            for subset in combinations(range(1, n), bound - 2):
                maximal = [3] + [3 if j in subset else r - 1 for j in range(1, n)]
                if settled(table, maximal):
                    raise ValueError(('dominated bound', name, r, maximal))
                checked += 1
    return dict(panels=len(rows), witnesses=len(rows), maximal_violations_checked=checked,
                aggregate=totals, minimum=sum(a*b for a,b in zip(totals, (1, 2, 6))))


if __name__ == '__main__':
    report = check()
    print(report)
    (ROOT / 'frontier_audit.json').write_text(json.dumps(report, indent=2)+'\n')
