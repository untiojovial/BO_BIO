"""Read topology and coordinates only. No SD energy properties are parsed here."""
from pathlib import Path
import csv
import hashlib
from collections import defaultdict
from functools import lru_cache
import re
import tarfile
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from phase2.external import CACHE, get, coordinates
from phase2.overlap import URL as PILOT

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
SHA = 'd15c20f669f19c0fed180eb1603ef959d44baa07cdfc383b8726856edcff7dca'
URL = ('https://raw.githubusercontent.com/openforcefield/qca-dataset-submission/'
       'e30e7d6ebb51537fdae85c01b342a7b85afad987/submissions/'
       '2026-02-12-TorsionNet500-Re-optimization-TorsionDrives-v4.0/'
       'TorsionNet500_qm_opt_geometries.sdf')


def save(path,rows):
    with path.open('w') as f:
        writer = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def digest(tag):
    return hashlib.sha256(('bo5/'+tag).encode()).hexdigest()


def source():
    blob = get(URL,'tn500.sdf')
    if hashlib.sha256(blob).hexdigest()!=SHA:
        raise ValueError('TorsionNet500 digest mismatch')
    return blob


@lru_cache(None)
def blocks():
    rows = source().decode().split('$$$$\n')
    if len(rows)!=12001 or rows[-1]:
        raise ValueError('SDF layout')
    result = []
    for k,item in enumerate(rows[:-1]):
        angle = int(re.search('TORSION_ANGLE>\\n([-0-9]+)',item)[1])
        if angle!=15*(k%24-11):
            raise ValueError('wrong angle')
        result.append(item.split('M  END')[0]+'M  END\n')
    return result


def mol(i,k):
    m = Chem.MolFromMolBlock(blocks()[i*24+k],removeHs=False)
    if m is None:
        raise ValueError('SDF graph')
    return m


def canonical(z,pairs,prune=False,generic=False):
    # Element and adjacency only, independent of bond order and stereochemistry.
    adj = {u:set() for u,a in enumerate(z) if a>1}
    for u,v in pairs:
        if u in adj and v in adj:
            adj[u].add(v)
            adj[v].add(u)
    if prune:
        while True:
            leaves = [u for u in adj if len(adj[u])<2]
            if not leaves:
                break
            for u in leaves:
                for v in adj.pop(u):
                    adj[v].discard(u)
    out = Chem.RWMol()
    ids = {}
    for u in adj:
        atom = Chem.Atom(6 if generic else int(z[u]))
        atom.SetNoImplicit(True)
        ids[u] = out.AddAtom(atom)
    for u in adj:
        for v in adj[u]:
            if u<v:
                out.AddBond(ids[u],ids[v],Chem.BondType.SINGLE)
    return Chem.MolToSmiles(out,canonical=True,isomericSmiles=False)


def signatures(m):
    z = [a.GetAtomicNum() for a in m.GetAtoms()]
    pairs = [(b.GetBeginAtomIdx(),b.GetEndAtomIdx()) for b in m.GetBonds()]
    return canonical(z,pairs),canonical(z,pairs,True),canonical(z,pairs,True,True)


def xyz_signatures(atoms):
    tab = Chem.GetPeriodicTable()
    z = [tab.GetAtomicNumber(a[0].capitalize()) for a in atoms]
    xyz = np.asarray([a[1:4] for a in atoms],float)
    rad = np.array([tab.GetRcovalent(a) for a in z])
    dist = np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
    pairs = list(zip(*np.where(np.triu((dist>0)&(dist<1.2*(rad[:,None]+rad)),1))))
    return canonical(z,pairs),canonical(z,pairs,True),canonical(z,pairs,True,True)


def previous():
    blob = get(PILOT,'pilot.tar.gz')
    if hashlib.sha256(blob).hexdigest()!='d86d05785df1558722c3ed184aa196d706ea4131100951240739c07b8549ac50':
        raise ValueError('development digest')
    seen = defaultdict(set)
    with tarfile.open(CACHE/'pilot.tar.gz','r|gz') as archive:
        for item in archive:
            if item.name.endswith('/SMILES/molecules.smi'):
                for row in archive.extractfile(item).read().decode().splitlines():
                    if not row.strip():
                        continue
                    m = Chem.MolFromSmiles(row.split()[0])
                    if m is not None:
                        seen['pilot_smi'].add(signatures(m))
            if '/geometries/' in item.name and item.name.endswith('.xyz'):
                atoms = [l.split() for l in archive.extractfile(item).read().decode().splitlines()[2:] if l.strip()]
                seen['pilot_xyz'].add(xyz_signatures(atoms))
    for atoms in coordinates().values():
        seen['external_xyz'].add(xyz_signatures(atoms))
    for s in set(r['smiles'] for r in read(HERE.parent/'phase4/results/energies.csv')):
        seen['timing'].add(signatures(Chem.MolFromSmiles(s)))
    save(OUT/'previous.csv',[dict(source=s,graph=g,core=c,family=f)
                              for s,b in seen.items() for g,c,f in sorted(b)])
    return set.union(*seen.values())


def design(prior):
    old_graph,old_core,old_family = map(set,zip(*prior))
    rows = []
    for i in range(500):
        m = mol(i,0)
        g,c,f = signatures(m)
        bad = (Chem.GetFormalCharge(m) or any(a.GetNumRadicalElectrons() or a.GetNumImplicitHs()
                                                for a in m.GetAtoms()) or
               not AllChem.MMFFHasAllMoleculeParams(m))
        why = ('ineligible' if bad else 'same_graph' if g in old_graph else 'acyclic' if not c
               else 'same_core' if c in old_core else '')
        rows.append(dict(id=i,heavy=m.GetNumHeavyAtoms(),graph=g,core=c,family=f,
                         old_family=int(f in old_family),status=why))
    already = set()
    for r in sorted(rows,key=lambda r:digest('pick/'+str(r['id']))):
        if not r['status']:
            r['status'] = 'duplicate_core' if r['core'] in already else 'include'
            already.add(r['core'])
    return rows


if __name__=='__main__':
    from collections import Counter
    cohort = design(previous())
    save(OUT/'cohort.csv',cohort)
    use = [r for r in cohort if r['status']=='include']
    print(Counter(r['status'] for r in cohort))
    print(len(use),len({r['family'] for r in use}),sum(not r['old_family'] for r in use))
    print(Counter(r['heavy'] for r in use))
    print(Counter(r['family'] for r in use).most_common(5))
