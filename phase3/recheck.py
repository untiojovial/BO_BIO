"""Follow-up of exhausted comparisons. Preserve original limits and counts."""
from .bench import cases, ROOT
from .smt import Check, Unknown
import csv


def main():
    with (ROOT/'bench.csv').open() as f:
        rows = list(csv.DictReader(f))
    with (ROOT/'recheck.csv').open('w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(['n','kind','rep','smt','cuts','cap'])
        for item,r in zip(cases(),rows,strict=True):
            if r['smt'] != 'unknown':
                continue
            s = Check(item['orders'],item['lo'],item['hi'],cut_limit=1000)
            try:
                d = s.classify()
                if d != int(r['native']):
                    raise ValueError(item)
            except Unknown:
                d = 'unknown'
            out.writerow([item['n'],item['kind'],item['rep'],d,s.cuts,1000])
            print(item['n'],item['kind'],d,s.cuts)


if __name__ == '__main__':
    main()
