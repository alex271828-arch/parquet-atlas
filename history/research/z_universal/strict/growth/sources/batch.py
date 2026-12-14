"""For a specified inclusive deficit range use the existing parallel worker on all jobs."""
from pathlib import Path
import sys
from early import edit,build,Q,profile_rim
import argparse


def group(folder,high):
    if not 3<=high<=12:raise ValueError('deficit')
    edit(folder/'parallel.cpp', [('hi = lo;',f'hi = {high};'),('lo > 12 ||','lo > hi ||')])
    profile_rim.build(folder)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--reuse',type=Path,help='optional table bundle from balance_search in rectangle root order')
    p.add_argument('--hi',type=int,default=7)
    a=p.parse_args()
    build(a.folder,'by-R',a.reuse)
    group(a.folder,a.hi)
