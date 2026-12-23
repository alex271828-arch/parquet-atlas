"""Attribute words with an indeterminate direction to the first Gram pivot."""
import argparse,ctypes,json,subprocess
from pathlib import Path
from time import monotonic
import numpy as np
from search import HERE,contact,digest
NAMES=('mapped','0: 2,6','11: 6,26','0 and 11 (2,6 interval reported)','3: 11,0','20: 12,26')
def run(a):
    t=monotonic();meta=a.manifest.read_bytes();p=json.loads(meta)
    if 'rounds' in p:
        fp=a.manifest.with_suffix('.npz');n=p['rounds'][-1]['live_rectangles'];w=p['rounds'][-1]['remaining_words']
    else:fp=a.manifest.parent/p['frontier'];n=p['history'][-1]['rectangles'];w=p['history'][-1]['words']
    file=fp.read_bytes()
    if p['frontier_sha256']!=digest(file):raise ValueError('Input hash')
    with np.load(fp) as bank:rows=bank['rows']
    if len(rows)!=n or sum(int(s).bit_count() for s in rows[:,4])!=w:raise ValueError('Input incomplete')
    src=HERE/'pivots.cpp';key=digest(b''.join(f.read_bytes() for f in [src,*contact.FILES]));so=HERE/('pivots-'+key[:14]+'.dylib')
    if not so.exists():subprocess.run(['clang++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(src),'-o',str(so)],check=True)
    lib=ctypes.CDLL(str(so));lib.first_pivot.argtypes=[ctypes.c_void_p,ctypes.c_int]+[ctypes.c_void_p]*3
    d=p['depth'];labels=np.full(32,-1,np.int32);low=np.zeros(32);high=low.copy()
    counts=np.zeros(6,int);lower=[[] for _ in NAMES];upper=[[] for _ in NAMES]
    for row in rows:
        lib.first_pivot(row.ctypes.data,d,labels.ctypes.data,low.ctypes.data,high.ctypes.data)
        unique,sizes=np.unique(labels[labels>=0],return_counts=True);counts[unique]+=sizes
        for j in unique:
            if j:
                lower[j].extend(low[labels==j]);upper[j].extend(high[labels==j])
    detail={}
    for i in range(len(NAMES)):
        info={'words':int(counts[i])}
        if i and counts[i]:
            l=np.array(lower[i]);h=np.array(upper[i])
            info.update(interval_includes_zero=int(sum(l<=0)),min_squared_lower=float(min(l)),max_squared_lower=float(max(l)),min_squared_upper=float(min(h)),max_squared_upper=float(max(h)),median_squared_upper=float(np.median(h)))
        detail[NAMES[i]]=info
    doc=dict(manifest_sha256=digest(meta),frontier_sha256=digest(file),depth=d,n=n,words=w,details=detail,seconds=monotonic()-t,free=sum(int(x) for x in counts[1:]))
    if counts.sum()!=w:raise ArithmeticError(('Missing',counts.sum(),w))
    a.out.write_text(json.dumps(doc,indent=2));print(json.dumps(doc,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('manifest',type=Path);p.add_argument('out',type=Path);run(p.parse_args())
