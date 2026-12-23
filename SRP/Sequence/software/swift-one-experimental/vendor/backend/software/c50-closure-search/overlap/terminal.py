"""Apply a face-derived fourth-anchor check to the exact remaining angular rectangles."""
import argparse,ctypes,json,subprocess
from pathlib import Path
from time import monotonic
import numpy as np
from search import HERE,contact,digest,verify
from reciprocal import words
AUX=r"""
static bool additional(P left,P right,P v8,P tip,P far,P far28){
    using namespace arm;
    P a=neg(left,right),b=neg(tip,right),c=neg(far,right);
    P x=cp(b,c),y=cp(c,a),z=cp(a,b);
    P H=sum(times(A(.5)*(n2(a)+A(1)-A(ph*ph)),x),sum(times(A(.5)*n2(b),y),times(A(.5)*n2(c),z)));
    A F=n2(H)-square(dp(a,x));
    if(nonzero(F.range))return false;
    return true;
}
"""
def native():
    src=HERE.parent/'contact_cross/cross.cpp';s=src.read_text();i=s.index('static bool support(');code=s[:i]+AUX+s[i:]
    code=code.replace('&&support(left,right,b.A8,T,far[j],far28[j])','&&additional(left,right,b.A8,T,far[j],far28[j])')
    key=digest(code.encode()+b''.join(q.read_bytes() for q in contact.FILES));so=HERE/('terminal-'+key[:14]+'.dylib')
    if not so.exists():subprocess.run(['clang++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-fPIC','-shared','-x','c++','-','-iquote',str(src.parent),'-o',str(so)],input=code.encode(),check=True)
    lib=ctypes.CDLL(str(so));lib.cross_rows.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_void_p];return lib,key

def run(a):
    t=monotonic();p=json.loads(a.parent.read_bytes());raw=a.faces.read_bytes();fs=json.loads(raw)['faces']
    if p['keys']['input']!=digest(raw):raise ValueError('Unexpected faces')
    m=p['model'];opp,_=verify(fs,m)
    L,R=m['left_ends'];T=m['roles']['tip'];F=m['halfturn_tip']
    chords={}
    for f in fs:
        for i,l in enumerate(f):
            for j,q in enumerate(f):
                if j!=i:chords[l,q]=min((j-i)%len(f),(i-j)%len(f))
    found=[z for z in set().union(*map(set,fs)) if all(chords.get((z,q))==d for q,d in ((L,2),(R,1),(T,1),(F,1)))]
    if not found or not any(z in f and L in f and len(f)==5 for z in found for f in fs):raise ValueError('No registered four-anchor case')
    fp=a.parent.parent/p['frontier'];b=fp.read_bytes()
    if digest(b)!=p['frontier_sha256']:raise ValueError('Unverified data')
    with np.load(fp) as f:rows=f['rows']
    if words(rows)!=p['history'][-1]['words'] or len(rows)!=p['history'][-1]['rectangles']:raise ValueError('Incomplete parent')
    lib,key=native();before=words(rows);lib.cross_rows(len(rows),p['depth'],rows.ctypes.data);after=words(rows)
    out=a.out.with_suffix('.npz');row=rows[rows[:,4]!=0];np.savez_compressed(out,rows=row)
    doc=dict(parent_sha256=digest(a.parent.read_bytes()),source_hash=digest(b),faces_sha256=digest(raw),kernel_sha256=key,vertex=found,anchors=[L,R,T,F],source_words=before,open_words=after,open_rectangles=len(row),frontier_sha256=digest(out.read_bytes()),seconds=monotonic()-t)
    a.out.write_text(json.dumps(doc,indent=2));print(doc)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('faces','parent','out'):p.add_argument(n,type=Path)
    run(p.parse_args())
