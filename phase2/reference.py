"""Read the two frozen reference representations as data, never shell commands."""
import csv,io,re
from decimal import Decimal
import numpy as np
from .external import ids,load_candidates,get,RAW
from .freeze import check


def external():
    check()
    raw=get(RAW+'ref.csv','extref.csv','5efdade989bdf4bdce9032b23084915f6f5d8682').decode()
    text=get(RAW+'.res','ext.res','5ece6aefd61aaefbc3d6ed9e5237ce07f021bf4d').decode()
    csv_data={tuple(r['equation'].split(' -> ')):Decimal(r['reference'])
              for r in csv.DictReader(io.StringIO(raw))}
    res={}
    for line in text.splitlines():
        if line.startswith('$tmer '):
            words=line.split()
            if words[2:6]!=['x','-1','1','$w']:raise ValueError('unsupported coefficients')
            lhs,rhs=re.search(r'\{([^,]+),([^}]+)\}',words[1]).groups()
            res[lhs,rhs]=Decimal(words[6])
    if len(csv_data)!=259 or res!=csv_data:raise ValueError('reference mismatch')
    panels={}
    for name,X in load_candidates().items():
        ref=name+'_1'
        y=np.array([0. if k==ref else float(res[ref,k]) for k in ids(name)])
        panels[name]=(X,y)
    return panels
