"""An explicit convex realization for the disk-pruning counterexample."""
from pathlib import Path
import json
from flint.types._gr import gr_real_qqbar_ctx
K=gr_real_qqbar_ctx.new()
one=K(1);half=one/2; phi=(one+K(5).sqrt())/2
c=(phi-one)/2
s=(one-c*c).sqrt()
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(k,u):return tuple(k*x for x in u)
def dot(a,b):return sum((x*y for x,y in zip(a,b)),K(0))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
# Positively oriented pentagon, side four. The prism has height one.
top=[3,2,13,14,15]; bottom=[6,7,21,27,25]; x,y,dx,dy=K(0),K(0),one,K(0)
v={};directions=[]
for a,b in zip(top,bottom):
    v[a]=(x,y,half);v[b]=(x,y,-half);directions.append((dx,dy,K(0)))
    x,y=x+4*dx,y+4*dy; dx,dy=c*dx-s*dy,s*dx+c*dy
assert x==0 and y==0
# On each selected side, put a ridge at mid-height, half a unit in
# from either end and 1/sqrt(2) out from the old vertical rectangle.
for j,ua,ub in [(0,0,1),(3,28,29)]:
    d=directions[j];a,b=v[top[j]],v[top[(j+1)%5]]
    offset=(d[1]/K(2).sqrt(),-d[0]/K(2).sqrt(),-half)
    v[ua]=add(add(a,mul(half,d)),offset)
    v[ub]=add(sub(b,mul(half,d)),offset)
data=json.loads(Path(__file__).with_name('shelling-example.json').read_text())
checked=0; all_supports=0
for ids,word in data['faces']:
    xyz=[v[i] for i in ids]
    normal=cross(sub(xyz[1],xyz[0]),sub(xyz[2],xyz[0]))
    assert K.gt(dot(normal,normal),0)
    assert all(dot(normal,sub(p,xyz[0]))==0 for p in xyz)
    rest=[dot(normal,sub(p,xyz[0])) for i,p in v.items() if i not in ids]
    assert all(K.gt(t,0) for t in rest) or all(K.lt(t,0) for t in rest)
    all_supports+=len(rest)
    for j,p in enumerate(xyz):
        a=sub(xyz[j-1],p);b=sub(xyz[(j+1)%len(xyz)],p)
        cosine=dot(a,b)/(dot(a,a)*dot(b,b)).sqrt()
        assert cosine=={3:half,4:K(0),5:-c,6:-half}[word[j]]
        checked+=1
print(f"Exact convex realization: {len(v)} vertices, {len(data['faces'])} strictly supporting faces, {all_supports} strict off-face tests, {checked} corner angles.")
