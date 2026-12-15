"""Compute cheap features without SD properties. Retain failed panels."""
from multiprocessing import Pool
import json
import time
import numpy as np
from rdkit import Chem
from .cohort import OUT,read,digest,signatures,mol,save
from phase4.chem import predictors

ANGLES = (-150,-75,15,75,165,-105,120)


def indices(i):
    return [11+a//15 for part in (ANGLES[:5],ANGLES[5:]) for a in
            sorted(part,key=lambda u:digest(f'angle/{i}/{u}'))]


def selected():
    return [r for r in read(OUT/'cohort.csv') if r['status']=='include']


def geometry(i,n):
    ms = [mol(i,k) for k in indices(i)[:n]]
    elements = [[a.GetAtomicNum() for a in m.GetAtoms()] for m in ms]
    if any(x!=elements[0] for x in elements):
        raise ValueError('atom order')
    if len({signatures(m) for m in ms})!=1 or len({Chem.MolToSmiles(m) for m in ms})!=1:
        raise ValueError('graph drift')
    if any(Chem.GetFormalCharge(m) or any(a.GetNumRadicalElectrons() or a.GetNumImplicitHs()
                                         for a in m.GetAtoms()) for m in ms):
        raise ValueError('charge or hydrogens')
    z = np.array(elements[0],np.int32)
    xyz = np.array([m.GetConformer().GetPositions() for m in ms])
    if z.sum()%2 or not np.isfinite(xyz).all():
        raise ValueError('invalid coordinates')
    return z,xyz,ms


def timing_set():
    # Rank by number of spherical cc-pVDZ basis functions, no energy input.
    from pyscf import gto
    rows = []
    for r in selected():
        i = int(r['id'])
        m = mol(i,0)
        count = 0
        for a in m.GetAtoms():
            for shell in gto.basis.load('cc-pvdz',a.GetSymbol()):
                count += (2*shell[0]+1)*(len(shell[1])-1)
        rows.append((count,digest('time/'+str(i)),i,r['family']))
    chosen = {}
    for count,_,i,group in sorted(rows):
        chosen.setdefault(group,dict(id=i,nao=count,family=group))
    return list(chosen.values())[:8]


def features(row):
    i = int(row['id'])
    t = time.process_time()
    try:
        z,xyz,ms = geometry(i,7)
        x = predictors(z,xyz,ms)
        # Return unrounded relative energies, recenter within each menu later.
        return dict(id=i,slots=indices(i),x=x.tolist(),cpu=time.process_time()-t)
    except Exception as exc:
        return dict(id=i,error=repr(exc),cpu=time.process_time()-t)


def main():
    save(OUT/'timing_set.csv',timing_set())
    with (OUT/'features.jsonl').open('x') as stream, Pool(3) as pool:
        for j,record in enumerate(pool.imap(features,selected()),1):
            print(json.dumps(record,separators=(',',':'),allow_nan=False),file=stream,flush=True)
            if j%20==0 or 'error' in record:
                print(j,record.get('error',''),flush=True)


if __name__=='__main__':
    main()
