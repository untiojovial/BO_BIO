"""Exploratory second physical run, with order reversed within and across blocks."""
from multiprocessing import Pool
from .run import bench, schedule, ROOT


def main():
    root = ROOT/'repeat'
    root.mkdir(exist_ok=False)
    tasks = [(root,j,arms[::-1]) for j,arms in reversed(list(schedule()))]
    with Pool(3) as pool:
        pool.map(bench,tasks,chunksize=1)


if __name__=='__main__':
    main()
