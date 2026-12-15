"""Exploratory external lower bounds. Never imported by the planner."""
import csv,itertools
from .policy import Panel,Oracle,MAIN,INF
from .external import HERE
from .reference import external
from .audit import can_win,prepare,winners


def minimum(p,y,menu,schedule):
    # Every trace with reusable credit corresponds to a vector of levels.
    # Enumerate vectors by paid total. Uncapped status, independent endpoint check.
    o=Oracle(y)
    o.buy(0,3)
    cells=[None]+[[(-INF,INF)]+[o.buy(i,k)[:2] for k in (1,2,3)] for i in range(1,len(y))]
    negative=not menu['full']
    for i,(cost,levels) in enumerate(schedule,1):
        chosen=[(0,0)]+[cells[j][k] for j,k in enumerate(levels,1)]
        lo,hi=zip(*chosen)
        if not negative and p.s.status(lo,hi,0)==-2:continue
        d=p.s.status(lo,hi,-1)
        if d==-2:continue
        if negative:
            if d!=-1 or any(can_win(a,menu['menu'],lo,hi,[65536]) is not False for a in menu['menu']):
                raise ValueError('negative mismatch')
        elif d not in winners(menu['menu'],lo,hi):raise ValueError('positive mismatch')
        return [cost,i,'3'+''.join(map(str,levels))]
    raise ValueError('missing solution')


def main():
    schedules=[sorted((9+sum(MAIN[k] for k in lv),lv) for lv in itertools.product(levels,repeat=7))
               for levels in [(0,1,2,3),(0,3)]]
    with (HERE/'results/hindsight.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(['name','minimum','visited','levels','minimum_direct','visited_direct','levels_direct'])
        for name,(X,y) in external().items():
            panel=Panel(X)
            info=prepare(X,y)
            w.writerow([name,*minimum(panel,y,info,schedules[0]),*minimum(panel,y,info,schedules[1])])


if __name__=='__main__':main()
