"""Generate manuscript tables from the locked outputs. Run in paper/."""
import csv
from pathlib import Path
src=Path(__file__).resolve().parents[1]/'phase2/results'
def rows(tag):
    with (src/f'{tag}.csv').open() as f:return list(csv.DictReader(f))

costs={(r['source'],int(r['case']),r['policy']):r for r in rows('summary')}
effects={(r['source'],int(r['case']),r['control']):r for r in rows('paired')}
arms={'gp':'GP plans','blind':'Exchangeable plans','shuffle':'Shuffled GP plans',
      'direct':'Direct GP plans','kg':'One-step minimax','info':'Information','degree':'Degree',
      'rounds':'Rounds','random':'Random'}
with open('policies.tex','w') as stream:
    for k,label in arms.items():
        d=costs['dev',0,k]
        e=costs['external',0,k]
        c=effects.get(('external',0,k))
        change='---' if not c else f"{float(c['gp_saving_pct']):.2f}"
        ci='---' if not c else f"[{float(c['lo95']):.2f}, {float(c['hi95']):.2f}]"
        print(label,'&',f"{float(d['mean_cost']):.3f} & {float(e['mean_cost']):.3f} & {float(e['mean_purchases']):.2f} & {change} & {ci}",r'\\',file=stream)
with open('sensitivity.tex','w') as stream:
    for case,label in enumerate(['1 / 3 / 9','1 / 2 / 4','1 / 4 / 16','1 / 3 / 9, no credit']):
        print(label,'&',' & '.join(f"{float(costs['external',case,p]['mean_cost']):.3f}" for p in arms),r'\\',file=stream)
with open('grid.tex','w') as stream:
    for s in ['dev','external']:
        for w in ['0.05','0.1','0.2']:
            r=[x for x in rows('origin') if x['source']==s and x['width']==w]
            print('Development' if s=='dev' else 'External','&',w,'&',len(r),'&',
                  ' & '.join(str(sum(int(x[k]) for x in r)) for k in ('fixed','none_at_any','depends')),r'\\',file=stream)
