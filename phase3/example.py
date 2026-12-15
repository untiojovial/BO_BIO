"""Worked post hoc example. Only the simulated sensor has access to origins."""
import numpy as np
from .bayes import Grid, panels, PRICE
from .paths import Search


def simulate(x, sense, fee=2):
    grid = Grid(x)
    costs = grid.costs(fee)
    policies,_ = grid.plan(costs,grid.laws['gp'],grid.hindsight(costs))
    s = grid.start
    low, high = [0]+[-4]*grid.d, [0]+[4]*grid.d
    orders = np.argsort(x,axis=0).T.tolist()
    total = PRICE[3]+fee
    print(f'Anchor paid, cost {total}')
    while True:
        result = Search(orders,low,high).classify()
        if result != -2:
            print('Impossibility certified' if result==-1 else f'Certified method {result}')
            return result,total
        consistent = np.all((grid.worlds>=low[1:]) & (grid.worlds<high[1:]),axis=1)
        actions = np.unique(policies[s][1,consistent])
        if len(actions)!=1:
            raise ValueError('policy used unavailable information')
        j = int(actions[0])
        item,k,next_s = grid.choices[s][j]
        total += costs[s][j]
        s = next_s
        i = item+1
        l,h = sense(i,k)
        if not (low[i]<=l<h<=high[i] and h-l==2**(3-k) and (l+4)%(h-l)==0):
            raise ValueError('inconsistent sensor')
        low[i],high[i] = l,h
        print(f'Item {i}, level {k}, closed interval [{l},{h}], cost {total}')


def main():
    x = dict(panels())[2]
    def sensor(i,k):
        z = (0,-4,-4,-4,0)[i]
        w = 2**(3-k)
        left = (z+4)//w*w-4
        return left,left+w
    simulate(x,sensor)


if __name__=='__main__':
    main()
