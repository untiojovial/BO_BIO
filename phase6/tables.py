"""Generate the detailed numerical tables for the supplement."""
from pathlib import Path
import csv

HERE = Path(__file__).parent


def read(name):
    with (HERE/'results'/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def emit(name,rows):
    (HERE/'paper'/f'{name}.tex').write_text(''.join(' & '.join(map(str,r))+r'\\'+'\n' for r in rows))


def main():
    pairs = read('pairs')
    alt = {r['id']:int(r['new']) for r in read('alternative') if r['k']=='0'}
    paths = {r['id']:r['path'] for r in read('traces') if r['source']=='acyclic'
             and r['r']=='50000' and r['arm']=='gp' and r['k']=='0'}
    rows = []
    for r in pairs:
        i = r['id']
        cap = {'inf':r'$\infty$','-1':'none'}.get(r['cap'])
        if cap is None:
            cap = f"{int(r['cap'])/1e6:.6f}"
        rows.append([i,r['basis'],r['first'].upper(),paths[i] or '--',
                     r['decision'] if r['decision']!='-1' else r'$\bot$',cap,
                     'yes' if alt[i] else 'no',f"{float(r['full_cpu']):.2f}",f"{float(r['gp_cpu']):.2f}"])
    emit('systems',rows)
    rows = []
    for r in read('summary'):
        if r['source']=='acyclic':
            rows.append([r['k'],f"{int(r['r'])/1e6:.3f}"]+
                        [r[k] for k in ('covered','unique','degree','uniform','gp','gap_gp','gap_shuffle','floor')])
    emit('sweep',rows)


if __name__=='__main__':
    main()
