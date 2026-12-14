"""Exclude inventories lacking even one admissible collar for a required facet.

Share fold-supported palette menus. Each feature records the full contact
demand and the total vertex corners of one collar. Identical features need
only one feasibility probe.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from time import monotonic
from collars import CollarTable, _corner_totals, _STRIDE
from face_budgets import inventories
from global_collar_cost import menu_class
from global_collar_menu import prepared
from collar_inventory import face_type
from collars import LABEL


def feature_list(tab,bins,folder):
    kinds=tuple(sorted(tab.inventory))
    full,classes=prepared(kinds,tab.stars,bins,str(folder))
    features=defaultdict(set)
    for (near,degree,inc),rings in classes.items():
        kinds={('P' if len(r)==5 else 'T' if len(r)==3 else
                'R' if r[0][0]==90 else 'A' if r[0][0]==r[2][0] else 'Z') for r in rings if r in full}
        if not kinds:continue
        i=dict(zip(tab.corners,inc))
        j=i.get(108,0);h=(360*degree-sum(a*b for a,b in i.items())-12*j)//30
        for k in kinds:features[k].add((near,degree,j,h,i.get(90,0),i.get(120,0)))
    return {k:sorted(fs,key=lambda f:(sum(f[0]),f[3])) for k,fs in features.items()}


def supported(v,p,t,r,u,features):
    necessary=['Z']
    if t:necessary.append('T')
    if r:necessary.append('R')
    if p:necessary.append('P')
    for k in necessary:
        for (mp,mr,mu,mtu),n,j,h,rr,b in features.get(k,()):
            if mp>p or mr>r or mu>u or mtu>t+u or 4*r<rr or 2*u<b:continue
            bits=_corner_totals(v-n,5*p-j,24-2*p-h,min(3,p))
            if bits & (1 << ((4*r-rr)*_STRIDE + 2*u-b)):break
        else:return False
    return True


def run(bins,folder,output):
    start=monotonic();byclass=defaultdict(list)
    for v,b in inventories():
        if b[3]==2:byclass[menu_class(b)].append((v,b))
    reports=[];excluded=[]
    for jobs in sorted(byclass.values(),key=len,reverse=True):
        tab=CollarTable(dict(zip('TRAZP',jobs[0][1])))
        features=feature_list(tab,bins,folder)
        ruled=[]
        for v,(t,r,a,z,p) in jobs:
            u=a+z
            if not supported(v,p,t,r,u,features):ruled.append((v,p,t,r,u))
        excluded.extend(ruled)
        reports.append(dict(jobs=len(jobs),excluded=len(ruled)))
        print('tables',len(reports),'groups',sum(x['jobs'] for x in reports),'excluded',len(excluded),'s',round(monotonic()-start,2),flush=True)
    out=dict(grouped_inventories=sum(len(x) for x in byclass.values()),excluded=len(excluded),fold_bins=bins,
             open=sum(len(x) for x in byclass.values())-len(excluded),
             removed_groups=sorted(excluded),seconds=round(monotonic()-start,3))
    output.write_text(json.dumps(out,separators=(',',':'))+'\n')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path);p.add_argument('output',type=Path);p.add_argument('--bins',type=int,default=64)
    a=p.parse_args();run(a.bins,a.cache,a.output)
