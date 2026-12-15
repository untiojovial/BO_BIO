"""Check raw evidence or compare a second run while excluding measurements."""
import argparse
import csv
import json
from pathlib import Path
from .bench import ROOT
from .screen import verify


def read_csv(root, name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))


def records(root):
    with (root/'instances.jsonl').open() as f:
        items = list(map(json.loads,f))
    with (root/'screen.jsonl').open() as f:
        screens = list(map(json.loads,f))
    rows = read_csv(root,'bench.csv')
    extended = {(r['n'],r['kind'],r['rep']):r for r in read_csv(root,'recheck.csv')}
    native = smt = both = extra = 0
    outcomes = []
    for item,r,c in zip(items,rows,screens,strict=True):
        key = r['n'],r['kind'],r['rep']
        if any((str(a['n']),a['kind'],str(a['rep']))!=key for a in (item,c)):
            raise ValueError('different inputs')
        if r['native']:
            native += 1
            if r['native']!=r['path']:
                raise ValueError(key)
        if r['smt']:
            smt += 1
            got = extended[key]['smt'] if r['smt']=='unknown' else r['smt']
            if got!=r['native']:
                raise ValueError(key)
        proof = c['proof']
        if proof:
            verify(proof,item['orders'],item['lo'],item['hi'])
            if r['path'] in ('nodes','states'):
                extra += 1
            elif str(proof['result'])==r['path']:
                both += 1
            else:
                raise ValueError(key)
        outcomes.append(({k:v for k,v in r.items() if k not in ('cpu_ns','smt_cpu_ns','peak_bytes')},
                         proof))
    if (len(outcomes),native,smt,both,extra)!=(405,216,180,221,35):
        raise ValueError('unexpected verification counts')
    return outcomes


def panel_risk(root):
    # The minimax guarantee averages panels. Check the worst individual case.
    rows = read_csv(root,'responses.csv')
    for g in json.loads((root/'game.json').read_text()):
        cost = {(int(r['index']),int(r['panel']),m):float(r[m]) for r in rows
                if int(r['fee'])==g['fee'] for m in g['models']}
        regrets = []
        for panel in range(32):
            for j,m in enumerate(g['models']):
                paid = sum(part['weight']*cost[part['index'],panel,m] for part in g['support'])
                regrets.append((paid-cost[j,panel,m],panel,m))
        largest,panel,law = max(regrets)
        print(f"Fee {g['fee']} worst panel regret {largest:.6f} on panel {panel} under {law}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--compare',type=Path,help='results directory of an independent run')
    parser.add_argument('--strict-cuts',action='store_true',help='require identical Z3 search lengths')
    args = parser.parse_args()
    other = args.compare
    results = records(ROOT)
    panel_risk(ROOT)
    print('405 benchmark cases, 256 constructive proofs, 216 C++ and 180 SMT comparisons verified')
    if other:
        cut_differences = []
        for (base,proof),(repeat,replay) in zip(results,records(other),strict=True):
            left, right = base.pop('cuts'),repeat.pop('cuts')
            if base!=repeat or proof!=replay:
                raise ValueError(('decision, search state or proof mismatch',base,repeat))
            if left!=right:
                cut_differences.append((base['n'],base['kind'],base['rep'],left,right))
        print(f'Z3 cut counts differ on {len(cut_differences)} rows')
        if args.strict_cuts and cut_differences:
            raise ValueError(('first different cut count',cut_differences[0]))
        names = ['instances.jsonl','features.csv','policies.csv','bounds.csv','game.json',
                 'scores.csv','responses.csv','recheck.csv','means.csv','frontier.json','audit.json']
        for name in names:
            if (ROOT/name).read_bytes()!=(other/name).read_bytes():
                raise ValueError(name)
        print('Matched deterministic records and 11 complete files')


if __name__=='__main__':
    main()
