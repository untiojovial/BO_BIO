"""Exploratory dependence of terminal identifiability on bin size and origin."""
import numpy as np
from .analysis import save
from .run import dataset
from .policy import Solver


def main():
    rows=[]
    for source in ('dev','external'):
        for name,(X,y) in dataset(source).items():
            for width in (50_000,100_000,200_000):
                fails=[]
                for anchor in range(len(X)):
                    ids=[anchor]+[i for i in range(len(X)) if i!=anchor]
                    s=Solver(np.argsort(X[ids],axis=0,kind='stable').T)
                    z=np.rint((y[ids]-y[anchor])*1e6).astype(int)//width
                    hi=z+1
                    hi[0]=0
                    fails.append(s.status(z,hi)==-1)
                rows.append(dict(source=source,name=name,width=width/1e6,
                                 fixed=int(fails[0]),none_at_any=int(all(fails)),
                                 depends=int(any(fails) and not all(fails)),mean_failure=np.mean(fails)))
    save('origin.csv',rows)
    for source in ('dev','external'):
        for width in (.05,.1,.2):
            subset=[r for r in rows if r['source']==source and r['width']==width]
            print(source,width,*(sum(r[k] for r in subset) for k in ('fixed','none_at_any','depends')),
                  np.mean([r['mean_failure'] for r in subset]))


if __name__=='__main__':main()
