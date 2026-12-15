"""Exploratory sources of savings and a change of reference from MP2 to HF."""
from pathlib import Path
import argparse
from .analysis import ROOT,records,read,save,FACTOR
from .secondary import mask


def diagnostics(out):
    traces = read(out/'traces.csv')
    rows = []
    for source,i,a in records():
        d, = [r for r in traces if r['source']==source and int(r['id'])==i and r['arm']=='gp'
              and r['k']=='0' and r['r']=='50000']
        decision = int(d['choice'])
        hf = tuple(round(s['hf']*FACTOR*1e6) for s in a['steps'])
        x = a['x']
        hf_mask = mask(x,hf,50000,0)
        rows.append(dict(source=source,id=i,mp2_decision=decision,hf_mask=hf_mask,
                         retained=int(decision>=0 and hf_mask&(1<<decision)!=0),
                         positive_calls=int(d['calls']) if decision>=0 else 0,
                         negative_calls=int(d['calls']) if decision<0 else 0,
                         saved_negative=5-int(d['calls']) if decision<0 else 0,
                         saved_positive=5-int(d['calls']) if decision>=0 else 0))
    save(out/'diagnostics.csv',rows)
    for source in ('acyclic','timed','development'):
        group = [a for a in rows if a['source']==source]
        print(source,{k:sum(r[k] for r in group) for k in list(group[0])[4:]})


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT)
    diagnostics(parser.parse_args().out)
