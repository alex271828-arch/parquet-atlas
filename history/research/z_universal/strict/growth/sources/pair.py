"""Optional independent check of all R,Z two-pentagon maps in the requested range with disjoint pentagons.
Covers in that range every possible planar limit retaining all pentagons. No rank cut.
"""
import argparse
from pathlib import Path
from plain import build,edit,profile_rim

def pair(folder,table=None,hi=9):
    build(folder,False,hi,table)
    edit(folder/'parallel.cpp',[
        ('q.need[2] = 5*(12-d);','q.need[2] = 5*(12-d);\n        q.need[3] = 10;'),
        ('q.need[2] = j + 5*apex;', '''q.need[2] = j + 5*apex;
        q.need[3] = j;
        q.need[4] = int(j>1);''')])
    profile_rim.build(folder)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--table',type=Path)
    p.add_argument('--hi',type=int,default=9)
    a=p.parse_args()
    pair(a.folder,a.table,a.hi)
