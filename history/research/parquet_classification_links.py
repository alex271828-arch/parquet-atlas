"""Render links to the first matching model of each row and each nonempty intersection.

Rebuild from CRP after the original audit:
    node research/parquet_final_families.js
    node research/parquet_classification_small.js
    python3.10 research/parquet_classification_large_passes.py
    python3.10 research/parquet_final_html.py --site
"""
from collections import defaultdict
from pathlib import Path
import json
import re
from html import escape,unescape

root=Path(__file__).resolve().parents[1]
dist=root/'output/dodecahedral-explorer/dist'
pages=['./']+[s+'.html' for s in 'rotundas icosahedron beveled beveled-cuts wheels diamonds one-diamond no-contacts paths triangles prisms cycles'.split()]
kinds=['seam','rectangles0','rectangles1','trapezoids1','antiprism']

def read(name):return json.loads((root/'tmp'/f'{name}.json').read_text())
def plain(s):return unescape(re.sub('<[^>]+>','',str(s)))
def fmt(x):return f'{x:,}' if isinstance(x,int) else x
def target(family,h):
    if not h:return None
    if isinstance(h,int):h=f'#type-{h}'
    return pages[family-1]+h
def order(url):
    # In the first two families each cell has a separate range of type numbers.
    page,h=url.split('#')
    family=pages.index(page)+1
    if h=='bare':return (1,4,0,1)
    *cell,n=h.split('-')
    if family==2:cell[0]=kinds.index(cell[0])
    return (family,*map(int,cell if family<3 else []),int(n))
def first(items):return min(filter(None,items),key=order,default=None)
def group(items,field):
    result=defaultdict(list)
    for x in items:result[x[field]].append(x)
    return result
def anchor(url,value,topic='',tab=True):
    f,*_,n=order(url)
    label='Bare dodecahedron' if url.endswith('#bare') else f'Type {n:,}'
    title=escape('Open '+label+' in '+names[f-1],quote=True)
    attr=' title="'+title+'"'
    if not tab:attr+=' tabindex="-1"'
    if topic:attr+=' aria-label="'+escape(f'{plain(topic)}, {plain(value)}. ',quote=True)+title+'"'
    return f'<a href="{url}"{attr}>{value}</a>'

a=read('final-families')
small=read('classification-small')
passes={**read('classification-large-passes'),**small['passes']}
p=read('final-pass')
names=p['families']
names[1]='Paired pentagonal rotundas'
pass_urls={i:{k:target(i,v) for k,v in passes[str(i)].items()} for i in range(1,14)}
for i,row in enumerate(p['rows'],1):
    assert set(pass_urls[i])=={k for k,v in zip(p['passes'],row) if v}
home={i:first(links.values()) for i,links in pass_urls.items()}
assert [order(home[i])[-1] for i in range(1,14)]==[1]*13
def pass_start(s):return first(r.get(s) for r in pass_urls.values())
def starts(family,items):
    n=min((r['first'] for r in items),default=None)
    return target(family,n)
def graph(family,k):return target(family,small['graphs'][str(k)])
def form(family,x):
    v=small['forms'][str(family)][str(x['n'])]
    assert v==x['first']
    return target(family,v)
def empty(x):return target(9,small['empty'][str(x['g'])+','+str(x['s'])])
def matrix(columns,offset=1):
    # Only count columns are intersections. Other cells select the whole row.
    return {offset+i:v for i,v in enumerate(columns)}
def pass_targets(family,passlist):
    return [pass_urls[family][q] for q in passlist]

# Count in the same order that rotundas.js walks cores, independently of join labels.
rot=json.loads((dist/'rot-data.js').read_text().split('=',1)[1].strip().rstrip(';'))
offset=defaultdict(int)
seams={}
for j,tips,_,_,_,counts in rot['rows']:
    kind=rot['joins'][j][0]
    poles=sum(t>=30 for t in tips)
    start=offset[kind,poles]+1
    seams.setdefault((j,poles),target(2,f'#{kind}-{poles}-{start}'))
    offset[kind,poles]+=sum(counts)
for j,item in enumerate(a['joins']):
    for pole,n in enumerate(item['rows']):
        assert bool(n)==((j,pole) in seams)
        if n:
            preceding=sum(q['rows'][pole] for q in a['joins'][:j] if q['kind']==item['kind'])
            assert order(seams[j,pole])[-1]==1+preceding
destinations={
    'seats':[target(1,f"#{x['m']}-{x['u']}-1") for x in sorted(a['dodeca'],key=lambda x:(x['m'],x['u']))]+[target(1,'#bare')],
    'joins':[matrix([target(2,f'#{kind}-{q}-1') for q in range(3)],2) for kind in kinds],
    'seams':[matrix([seams.get((j,q)) for q in range(3)],2) for j in range(22)],
    'midpoint':[matrix([starts(3,(x for x in a['midpoint'] if x['k']==k and x['rule']==rule)) for rule in ['free','balance','cycles']],2) for k in range(13)],
    'patterns':[target(3,x['first']) for x in a['midpoint']],
    'diamonds':[form(7,x) for x in a['diamonds']],
    'empty':[first(map(empty,l)) for l in group(a['empty'],'g').values()],
    'variants':[empty(x) for x in a['empty']],
    'prisms':[matrix([target(12,small['prisms'].get(str(x['seed'])+','+str(t))) for t in range(3)]) for x in a['prisms']],
    'cycles':[graph(13,k) for k in group(a['cycles'],'shape')],
    'cycle_forms':[form(13,x) for x in a['cycles']],
    'summary':[matrix([first(v.get(q) for q in p['passes'][:16]),v.get('B'),first(v.get(q) for q in p['passes'][17:])]) for v in pass_urls.values()]
}
for i,key,axis in [(4,'br','p'),(5,'bi','k')]:
    cells=group(a[key],axis)
    bs=sorted(group(a[key],'b'))
    destinations[key]=[matrix([starts(i,[x for x in items if x['b']==b]) for b in bs]) for _,items in sorted(cells.items())]
    destinations[key+'-cores']=[starts(i,[x for x in cells[t] if x['b']==b]) for b,t in sorted({(x['b'],x[axis]) for x in a[key]})]
for i,key in [(6,'wheels'),(8,'one'),(10,'paths'),(11,'triangles')]:
    destinations[key]=[graph(i,k) for k in sorted(group(a[key],'shape'))]
    destinations[key+'-forms']=[form(i,x) for x in a[key]]
for i,v in pass_urls.items():
    destinations[f'family-{i}']=[v[s] for s in p['passes'] if s in v]
for s in p['passes']:
    destinations['pass-'+s]=[v[s] for v in pass_urls.values() if s in v]

def table(headers,records,key):
    links=destinations[key]
    assert len(links)==len(records),(key,len(links),len(records))
    def linked_row(row,link):
        cols=link if isinstance(link,dict) else {}
        url=first(cols.values()) if cols else link
        assert url and len(row)==len(headers)
        title=plain(row[0])
        if key in ['seats','br-cores','bi-cores','variants']:
            title=' · '.join(plain(headers[i])+' '+plain(row[i]) for i in [0,1])
        elif title.isnumeric():title=headers[0]+' '+title
        result=[]
        for i,v in enumerate(row):
            tag='td' if i else 'th'
            if i in cols:
                assert bool(cols[i])==bool(v),(key,title,i,v,cols[i])
            to=cols.get(i,url)
            label=fmt(v)
            if v=='':label=''
            elif not to:label='<span class="absent" aria-label="No types">–</span>'
            else:
                # Each distinct choice is keyboard accessible, with a full native
                # link in every cell for opening in a separate tab or copying.
                tab=i==0 or i in cols
                label=anchor(to,label,(title+' · '+headers[i] if i else title) if tab else '',tab)
            result.append(f'<{tag}>{label}</{tag}>')
        return '<tr>'+''.join(result)+'</tr>'
    totals=['Total']+[sum(c) if all(type(x)==int for x in c) else '' for c in list(zip(*records))[1:]]
    if isinstance(links[0],dict):
        sums={col:first(row.get(col) for row in links) for col in links[0]}
    else:sums=first(links)
    head=''.join(f'<th scope="col">{h}</th>' for h in headers)
    body=''.join(linked_row(row,link) for row,link in zip(records,links))
    return (f'<div class="scroll" tabindex="0"><table data-table="{escape(key)}"><thead><tr>{head}</tr></thead>'
            f'<tbody>{body}</tbody><tfoot>{linked_row(totals,sums)}</tfoot></table></div>')

