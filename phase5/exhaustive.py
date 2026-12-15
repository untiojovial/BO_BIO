"""Independent verification of every stop mask via grouping full reference orders."""
from itertools import combinations,permutations
from functools import lru_cache
import numpy as np
from .cohort import OUT,save
from .evaluate import Check
from .plans import features,menu


@lru_cache(None)
def projections(n):
    worlds = list(permutations(range(n)))
    offset = 0
    groups = []
    for k in range(n+1):
        index = {h:offset+j for j,h in enumerate(permutations(range(n),k))}
        for subset in combinations(range(n),k):
            groups.append([index[tuple(i for i in w if i in subset)] for w in worlds])
        offset += len(index)
    return np.asarray(groups,np.int32),offset


def verify(n,records):
    ids,count = projections(n)
    with np.load(OUT/f'plans{n}.npz') as data:
        for i,legal in zip(data['ids'],data['legal'],strict=True):
            check = Check(menu(records[i],n),list(range(n)))
            common = np.full(count,7,np.uint8)
            np.bitwise_and.at(common,ids,check.winner)
            np.testing.assert_array_equal(common,legal)
            yield dict(id=i,n=n,histories=count,stop=sum(common!=0),worlds=len(check.winner))


if __name__=='__main__':
    items = features()
    save(OUT/'exhaustive.csv',[r for n in (5,7) for r in verify(n,items)])
