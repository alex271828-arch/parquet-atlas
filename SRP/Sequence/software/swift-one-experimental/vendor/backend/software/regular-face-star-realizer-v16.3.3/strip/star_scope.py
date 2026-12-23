"""Apply the star-shaped admissibility scope to every native seven-bar chart."""
from itertools import combinations
import json
import re
from pathlib import Path


def piercing_header(faces):
    """Each triangle belongs to an actual regular panel; its candidate edge is disjoint."""
    edges=sorted({tuple(sorted((a,b))) for f in faces for a,b in zip(f,f[1:]+f[:1])})
    rows=[]
    for f in faces:
        for i in range(1,len(f)-1):
            for a,b in edges:
                if a in f or b in f:continue
                vertices=(a,b,f[0],f[i],f[i+1])
                mask=sum(1<<v for v in vertices)
                rows.append('{%dULL,{%s},false}'%(mask,','.join(map(str,vertices))))
    # If nonadjacent corners at the same vertex overlap internally, the two
    # incident panels already intersect in more than their common vertex.
    fans={}
    for f in faces:
        for i,v in enumerate(f):
            fans.setdefault(v,[]).append((f[i-1],f[(i+1)%len(f)]))
    for v,fan in sorted(fans.items()):
        for (a,b),(c,d) in combinations(fan,2):
            if len({a,b,c,d})!=4:continue
            vertices=(v,a,b,c,d)
            rows.append('{%dULL,{%s},true}'%(sum(1<<k for k in vertices),','.join(map(str,vertices))))
    # The sentinel covers even face lists without disjoint edges; it can never be scheduled.
    rows.append('{0,{0,0,0,0,0},false}')
    header=(Path(__file__).parent/'piercing.hpp').read_text()
    return header.replace('PIERCING_ROWS',',\n'.join(rows))


def adapt(files, replace_once):
    """All three native programs see the same signed domain and face tests."""
    model=json.loads(files['model.json'])
    faces=model['faces']
    files['piercing.hpp']=piercing_header(faces)
    triangles=','.join('{'+','.join(map(str,f[:3]))+'}' for f in faces)
    star=(Path(__file__).parent/'closed_kernel.hpp').read_text().replace('FACE_TRIPLES',triangles)
    files['closed_kernel.hpp']=star
    # The old compiler also produced a convex-vertex hinge table. It has no
    # meaning in this scope, and the widened programs contain no call to it.
    for key in ('hinges','conditions'):
        model.pop(key,None)
    files['model.json']=json.dumps(model,indent=2)+'\n'
    files['target.hpp'],removed=re.subn(r'static const int hinge_(?:edges|conditions)\[\]\[\d+\]=\{[^;]*\};\n',
                                        '',files['target.hpp'])
    if removed!=2:raise ValueError('Unexpected legacy hinge table format')
    # Full-domain v14 also produces an order-only companion; the v15 five-cycle
    # router uses only frame return, always over the unrestricted label domain.
    files.pop('order.cpp',None)
    files.pop('order-witness.json',None)
    for name in ('cover.cpp','height.cpp','frame.cpp'):
        if name not in files:continue
        code=replace_once(files[name],'void know(int k){known|=1ULL<<k;}',
                          '#include "piercing.hpp"')
        a=code.index(' // Triangle [9,8,16]'); b=code.index(' S c1,s1,c2,s2,ct,st;',a)
        code=code[:a]+' // The two contacts may have different local convexity signs.\n'+code[b:]
        code=replace_once(code,' known=0;\n // The two contacts',
                          ' known=0;\n try_kernel_quartets=u.u-u.l<=0x1p-22 && t.u-t.l<=0x1p-22;\n // The two contacts')
        code=replace_once(code,' if(sj.u<=0)throw Empty{};','')
        a=code.index('bool inside(const Tet&t){')
        b=code.index('#include "link_ranges.hpp"',a)
        code=code[:a]+'#include "closed_kernel.hpp"\n'+code[b:]
        code=replace_once(code,' for(const auto&t:ws)if(inside(t))return true;','')
        code=replace_once(code,' return bad_links();',' return closed_kernel_impossible();')
        if name=='frame.cpp':
            code=replace_once(code,'if(side.l>=0)','if(side.l>0)')
            code=replace_once(code,'else if(!(side.u<=0))','else if(!(side.u<0))')
        files[name]=code
    return files
