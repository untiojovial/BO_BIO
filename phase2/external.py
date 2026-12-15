"""Generate predictors without ever reading the external reference table."""
from pathlib import Path
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,urllib.request as http,csv
HERE=Path(__file__).resolve().parent
CACHE=HERE.parent/'.cache'
REV="af5098b5b16ff01e27d9a309be815723c1f5ae71"
REPO="grimme-lab/benchmark-37CONF8"
RAW=f"https://raw.githubusercontent.com/{REPO}/{REV}/"
ELIGIBLE="""18crown6 Artemizinin Atropine Bispidin Cembrene Cimetidine Cryptand222
Dapiprazole Eperisone Fotemustin GABA Gemcitabine Glufosinate Indometacin
Isradipine Knoevenagel_cond Liu_catal Mannosulfan Oseltamivir Pantoprazole
Propranolol ProstaglandinE1 Pyridoxalphosphate Quinuclidinyl RAMBO RH34
Rolipram Rosmaridiphenol Takemoto Triacetin Tsogoeva UH232 WAY100635 shiepox_depox""".split()
OVERLAP={'Gemcitabine':'astex_1p62','Rolipram':'omegapdb_1xn0'}
PANELS=[n for n in ELIGIBLE if n not in OVERLAP]
METHODS=("GFN2-xTB","GFN1-xTB","IPEA1-xTB")
Z={"H":1,"C":6,"N":7,"O":8,"F":9,"P":15,"S":16,"Cl":17}

def ids(name):
    return sorted([f"{name}_{i}" for i in range(1,9)],key=lambda k:hashlib.sha256(("v2/"+k).encode()).digest())

def get(url,name,sha=None):
    f=CACHE/name
    CACHE.mkdir(exist_ok=True)
    if f.exists(): b=f.read_bytes()
    else:
        with http.urlopen(url,timeout=60) as r:b=r.read()
    if sha and hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()!=sha:
        raise ValueError(name)
    if not f.exists():f.write_bytes(b)
    return b

def coordinates():
    meta=json.loads(get(f'https://api.github.com/repos/{REPO}/git/trees/{REV}?recursive=1','tree.json'))
    assert meta['sha']==REV and not meta['truncated']
    shas={x['path']:x['sha'] for x in meta['tree']}
    def geom(key):
        p=f'37CONF8/{key}/mol.xyz'
        lines=get(RAW+p,key+'.xyz',shas[p]).decode().splitlines()
        atoms=[row.split() for row in lines[2:] if row.strip()]
        assert len(atoms)==int(lines[0])
        return key,atoms
    with ThreadPoolExecutor(5) as pool:
        return dict(pool.map(geom,[k for n in ELIGIBLE for k in ids(n)]))

def generate():
    from tblite.interface import Calculator
    from importlib.metadata import version
    assert version('tblite')=='0.8.0'
    geoms=coordinates()
    vals=[]
    for name in PANELS:
        rows=[]
        for key in ids(name):
            atoms=geoms[key]
            z=np.array([Z[a[0].capitalize()] for a in atoms],np.int32)
            xyz=np.asarray([a[1:] for a in atoms],float)/0.529177210903
            assert z.sum()%2==0
            row=[]
            for method in METHODS:
                c=Calculator(method,z,xyz,charge=0.,uhf=0)
                c.set('verbosity',0);c.set('accuracy',.1);c.set('max-iter',500)
                row.append(float(c.singlepoint().get('energy'))*627.509469)
            rows.append(row)
        x=np.array(rows)
        vals.append(x-np.median(x,axis=0))
        print(name,flush=True)
    x=np.array(vals)
    assert np.isfinite(x).all()
    np.save(CACHE/'X.npy',x)
    f=HERE/'external_candidates.csv'
    if f.exists():np.testing.assert_allclose(x,np.stack(list(load_candidates().values())),atol=1e-6,rtol=0)
    else:
        with f.open('w') as stream:
            w=csv.writer(stream,lineterminator='\n')
            w.writerow(['system','local_id',*METHODS])
            for n,mat in zip(PANELS,x):
                for i,row in enumerate(mat):w.writerow([n,i,*[f'{a:.10f}' for a in row]])

def load_candidates():
    with (HERE/'external_candidates.csv').open() as stream:
        r=list(csv.reader(stream))[1:]
    assert [(a,b) for a,b,*_ in r]==[(n,str(i)) for n in PANELS for i in range(8)]
    return dict(zip(PANELS,np.array([row[2:] for row in r],float).reshape(-1,8,3),strict=True))

if __name__=='__main__':generate()
