"""Show each proof step for one recorded acyclic panel. No model download."""
import argparse
import json
from .analysis import ROOT,IDS,centers
from .radius import compile_rules,rankings,bounds,verdict
from .planner import Policies,samples


def explain(i=134,r=50000,k=0):
    a = json.loads((ROOT/'reference'/f'panel_{i:03}.json').read_text())
    p = json.loads((ROOT/'priors.json').read_text())[f'acyclic/{i}']
    import numpy as np
    x = np.asarray(a['x'])
    rules = compile_rules(rankings(x),k)
    policy = Policies(x,samples(**p),p['seed'])
    values = centers(a)
    print(f'Fragmento {i} | radio {r} micro-kcal/mol | margen {k}')
    print('Orden de las columnas  GFN2-xTB, GFN1-xTB, MMFF94s')
    print('Cada par muestra el radio ya garantizado y el máximo todavía posible.')
    print('El valor -1 excluye todos los radios. El valor inf admite cualquier radio finito.')
    obs = {}
    while True:
        thresholds = bounds(rules,obs)
        print('Compras',list(obs),'|',*thresholds)
        decision = verdict(thresholds,r)
        if decision is not None:
            print('Imposibilidad demostrada' if decision==-1 else
                  'Selección robusta de '+('GFN2-xTB','GFN1-xTB','MMFF94s')[decision])
            return decision,len(obs)
        j,_ = policy.choose(obs,'gp',None)
        obs[j] = values[j]


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--id',type=int,choices=IDS,default=134)
    parser.add_argument('--radius',type=int,default=50000)
    parser.add_argument('--slack',type=int,choices=(0,1),default=0)
    args = parser.parse_args()
    explain(args.id,args.radius,args.slack)
