"""Regenerate chemistry tables directly from saved evidence."""
import csv
from .audit import ROOT, ARMS

PAPER = ROOT.parent/'paper'


def read(name):
    with (ROOT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with (PAPER/(name+'.tex')).open('w') as f:
        for row in rows:
            print(' & '.join(str(v) for v in row)+chr(92)*2,file=f)


def main():
    totals = {(r['run'],r['arm']):r for r in read('summary') if r['subset']=='all'}
    labels = dict(full='Exhaustive',degree='Degree',uniform='Uniform',gp='GP',robust='Minimax')
    def val(k,m,p='cpu'):
        return f"{float(totals[k,m][p]):.2f}"
    write('timings',[(labels[m],int(float(totals['first',m]['queries'])),val('first',m),
                      val('first',m,'wall'),val('repeat',m),val('mean',m),val('mean',m,'shared'))
                      for m in ARMS])
    write('breakdown',[(labels[m],*(val('first',m,k) for k in
                                    ('geometry','predictors','planning','rhf','mp2'))) for m in ARMS])
    costs = {(int(r['panel']),r['arm']):int(float(r['queries'])) for r in read('panels')
             if r['run']=='first'}
    sense = read('sensitivity')
    rows = []
    for j,r in enumerate(sense):
        rows.append((j,r['smiles'],r['edges'],r['floor'],*(costs[j,m] for m in ARMS[1:]),
                     'yes' if int(r['tolerant']) else 'no'))
    write('systems',rows)


if __name__=='__main__':
    main()
