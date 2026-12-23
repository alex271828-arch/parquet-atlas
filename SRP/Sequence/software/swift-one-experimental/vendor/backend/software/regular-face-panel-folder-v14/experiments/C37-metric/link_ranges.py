"""Generate rigorous Euclidean distance bounds from the spherical vertex links of a face list."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import math,json
from flint import arb,ctx
HERE=Path(__file__).resolve().parent
def outward(x,lower):
    value=float(x.lower() if lower else x.upper())
    for _ in range(8):
        if (arb(value)<x if lower else arb(value)>x):return value
        value=math.nextafter(value,-math.inf if lower else math.inf)
    raise ValueError('Cannot obtain enclosing binary64 endpoint')
def real(q):return arb(q.numerator)/q.denominator
def cospi(q):return (real(q)*arb.pi()).cos()
def chord(n,k):return (arb.pi()*k/n).sin()/(arb.pi()/n).sin()
def link(fs,v):
    # Walk around v using adjacency rather than requiring input cycles to share an orientation.
    pieces={}
    for f in fs:
        if v not in f:continue
        i=f.index(v);s=f[i:]+f[:i];a,b=s[1],s[-1]
        pieces[a,b]=s;pieces[b,a]=[s[0],*reversed(s[1:])]
    neighbors={k[0]for k in pieces};cur=min(neighbors);first=cur;prior=None
    theta={};radii={};arcs=[];phase=F(0)
    while True:
        choices=sorted(y for x,y in pieces if x==cur and y!=prior)
        if not choices:raise ValueError('Broken vertex link')
        other=choices[0];face=pieces[cur,other];n=len(face);arcs.append(phase)
        for k,x in enumerate(face[1:],1):
            if x==first and phase:continue
            theta[x]=phase+F(k-1,n);radii[x]=chord(n,k)
        phase+=F(n-2,n);prior,cur=cur,other
        if cur==first:break
        if len(arcs)>len(neighbors):raise ValueError('Noncyclic vertex link')
    if len(arcs)!=len(neighbors):raise ValueError('Disconnected vertex link')
    return phase,arcs,theta,radii
def arc_bounds(a,b,phase,arcs):
    if a>b:a,b=b,a
    def split(lo,hi,cuts):
        nums=[lo,*[p for p in cuts if lo<p<hi],hi]
        lens=[x-y for x,y in zip(nums[1:],nums)];total=hi-lo
        return max(F(0),2*max(lens)-total),min(F(1),total)
    p=split(a,b,arcs);q=split(b,a+phase,sorted([*arcs,*[x+phase for x in arcs]]))
    return max(p[0],q[0]),min(p[1],q[1])
def generate(fs):
    fixed={tuple(sorted([a,b])) for f in fs for a,b in combinations(f,2)};ranges={}
    for v in sorted({i for f in fs for i in f}):
        phase,arcs,theta,radii=link(fs,v)
        for a,b in combinations(theta,2):
            pair=tuple(sorted((a,b)))
            if pair in fixed:continue
            lo,hi=arc_bounds(theta[a],theta[b],phase,arcs);r,s=radii[a],radii[b]
            lower=outward(r*r+s*s-2*r*s*cospi(lo),True);upper=outward(r*r+s*s-2*r*s*cospi(hi),False)
            prev=ranges.get(pair,(-math.inf,math.inf));ranges[pair]=(max(0.,lower,prev[0]),min(upper,prev[1]))
    return ranges
def save(ranges):
    rows='\n'.join('  {%d,%d,%s,%s},'%(a,b,m.hex(),M.hex())for (a,b),(m,M) in sorted(ranges.items()))
    (HERE/'link_ranges.hpp').write_text('''// Generated from actual C37 face cycles, in the native strip indexing.
// The bounds use the two fixed-length broken great-circle paths in each vertex link.
bool violates_link_ranges(int vertex=-1){
 struct Row {int a,b;double lo,hi;}; static constexpr Row R[]={
'''+rows+'''
 };
 for(const auto&r:R){
  if((vertex!=-1 && vertex!=r.a && vertex!=r.b)||!has(r.a)||!has(r.b))continue;
  I d=sq(I(P[r.a][0])-I(P[r.b][0]))+sq(I(P[r.a][1])-I(P[r.b][1]))+sq(I(P[r.a][2])-I(P[r.b][2]));
  if(finite(d)&&(d.l>r.hi||d.u<r.lo))return true;
 }
 return false;
}
''')
def main():
    model=json.loads((HERE.parent/'C37-strip/model.json').read_text())
    with ctx.workprec(192):ranges=generate(model['faces'])
    save(ranges)
    counters={k:[0,0]for k in range(3)}
    for line in open(HERE/'frontier-poses.tsv'):
        vals=line.split();k=int(vals[0]);p={int(vals[i]):[float(x)for x in vals[i+1:i+4]]for i in range(6,len(vals),4)}
        counters[k][0]+=1
        for (a,b),(lo,hi) in ranges.items():
            if a in p and b in p:
                d=sum((x-y)**2 for x,y in zip(p[a],p[b]))
                if d<lo-1e-7 or d>hi+1e-7:counters[k][1]+=1;break
    print('pairs',len(ranges),'sample violations',counters)
if __name__=='__main__':main()
