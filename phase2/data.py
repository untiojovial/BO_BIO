"""Integrity-checked raw single-point energies and the AxisForgeBO GP."""
import hashlib,types
import numpy as np
from collections import defaultdict
from .external import get
ROOT='https://raw.githubusercontent.com/'
BENCH=ROOT+'ghutchis/conformer-benchmark/0109c8ec7cff3c10d3617ed65392fffc81492755/energies/'
AXIS=ROOT+'untiojovial/AXISFORGE3D/80013bcb260dbbb6e6b620f115a441e8cc020015/axisforge_bo/models.py'
FILES={
'ccsdt':'6812a350e9406fab9d59c928477ffcaa922c79ca035ba62482ac07c774f50060',
'b97-3c':'0059e4c08469a8bff3f6034aa2a075fe6429f31dd6cc12b6026dbfbdb9b85453',
'pbe-svp':'c2341f81ceed2e28e7f07f56260d2793cc1f95d5e42146245bb89ddc0af35d6f',
'b3lyp-svp':'e38c84b46323cd9515ff1e5dbb057b3f4ff2644213eeb157826aca7383738b9d',
'wb97xd':'74c5294429da83c61c4f7166562b8185682f1a4c3cb7e089f47e4a72808a4a45'}

def read(url,digest):
    blob=get(url,url.split('/')[-1])
    if hashlib.sha256(blob).hexdigest()!=digest:raise ValueError(url)
    return blob

def models():
    m=types.ModuleType('axisforge_bo.models')
    exec(compile(read(AXIS,'075b468e050b4ea91ff9cdb104832edb0a7bc96a7a80c876c52ac2af00034dd2'),AXIS,'exec'),m.__dict__)
    return m

def dev():
    tables=[]
    groups=defaultdict(set)
    for f,sha in FILES.items():
        t={}
        for line in read(BENCH+f+'.txt',sha).decode().splitlines():
            mol,geo,*tag,val=line.split()
            k=mol,geo
            if k in t or tag!='FINAL SINGLE POINT ENERGY'.split():raise ValueError(k)
            t[k]=float(val)
            groups[mol].add(k)
        tables.append(t)
    panels={}
    for name,keys in sorted(groups.items()):
        if len(keys)!=10:continue
        order=sorted(keys,key=lambda x:hashlib.sha256(repr(x).encode()).digest())
        rows=np.array([[t.get(k,np.nan) for k in order] for t in tables])
        if not np.isfinite(rows).all() or any(len(set(x))!=10 for x in rows):continue
        X=rows[1:].T
        panels[name]=((X-np.median(X,axis=0))*627.509469,(rows[0]-rows[0,0])*627.509469)
    if len(panels)!=627:raise ValueError(len(panels))
    return panels

if __name__=='__main__':print(models().ExactGP,len(dev()))
