"""Post hoc check for near-symmetry, duplicate coordinates and torsion angles."""
import re
from itertools import combinations
import numpy as np
from rdkit.Chem import rdMolTransforms
from scipy.spatial.distance import pdist
from .cohort import source,OUT,save
from .inputs import geometry,indices,selected


def audit():
    frames = source().decode().split('$$$$\n')
    for row in selected():
        i = int(row['id'])
        z,xyz,mols = geometry(i,7)
        slots = indices(i)
        delta = []
        for k,m in zip(slots,mols):
            raw = re.search(r'TORSION_ATOMS_FRAGMENT>\n([^\n]+)',frames[24*i+k])[1]
            atoms = [int(a)-1 for a in raw.split()]
            angle = rdMolTransforms.GetDihedralDeg(m.GetConformer(),*atoms)
            delta.append(abs((angle-15*(k-11)+180)%360-180))
        dm = [pdist(y) for y in xyz]
        for n in (5,7):
            d,j,k = min((np.max(abs(dm[j]-dm[k])),j,k) for j,k in combinations(range(n),2))
            yield dict(id=i,n=n,max_angle_error=max(delta[:n]),distance_residual=d,
                       first=j,second=k,identical_coords=int(any(np.array_equal(xyz[a],xyz[b])
                                                                   for a,b in combinations(range(n),2))))


if __name__=='__main__':
    save(OUT/'geometry.csv',list(audit()))
