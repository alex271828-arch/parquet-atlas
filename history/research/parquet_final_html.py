"""Build a self-contained view of the Atlas and the original census.

Run after research/parquet_final_families.js and the pass, small and large audits.
By default only output/parquet-atlas-classification.html is written.
For the Atlas page run with --site after generating the link maps described
in parquet_classification_links.py.
"""
import sys
SITE='--site' in sys.argv
if SITE:
    import parquet_classification_links as links
import csv
import json
from html import escape
from math import cos, sin, pi
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
def load(name):
    return json.loads((ROOT / f'tmp/final-{name}.json').read_text())

atlas, ledger, small, large = map(load, ('families','pass','small','large'))
with (ROOT/'output/parquet-atlas-remainder/contact-shapes.csv').open() as src:
    shapes = {int(r['shape']): r for r in csv.DictReader(src)}
names, sizes, passes, rows = (ledger[k] for k in ('families','row_totals','passes','rows'))
names[1] = 'Paired pentagonal rotundas'
names[5] = 'Pentagonal wheel and its extension'
names[7] = 'One diamond and its extensions'
names[10] = 'Triangles and their extensions'
totals = ledger['totals']
total = ledger['grand_total']
assert len(rows) == len(names) == 13 and len(passes) == len(totals) == 28
assert sizes == list(map(sum,rows)) and totals == list(map(sum,zip(*rows)))
assert sum(sizes) == large['total'] + small['distinct'] == total == 53319718
assert large['roundTrips'] + 1 == large['total'] == sum(sizes[:5])
assert not any(small[k] for k in ('missing','duplicates','extra'))
assert all(int(shapes[i]['types']) == small['shapes'][str(i)] for i in shapes)

def fmt(x):
    return f'{x:,}' if isinstance(x,int) else x

def table(headers, records, key, footer=True):
    """The last column always contains distinct types. Numerical columns add."""
    def tr(tag, row):
        return '<tr>'+''.join(f'<{tag if i else "th"}>{fmt(v)}</{tag if i else "th"}>'
                             for i,v in enumerate(row))+'</tr>'
    assert all(len(r)==len(headers) for r in records)
    if SITE:return links.table(headers, records, key)
    body = ''.join(tr('td',r) for r in records)
    tail = ''
    if footer:
        totalrow = ['Total'] + [sum(c) if all(type(x)==int for x in c) else '' for c in list(zip(*records))[1:]]
        tail = '<tfoot>'+tr('td',totalrow)+'</tfoot>'
    return ('<div class="scroll" tabindex="0"><table><thead>'+tr('th',headers)+'</thead><tbody>'
            +body+'</tbody>'+tail+'</table></div>')

def more(title, body):
    return f'<details class="more"><summary>{title}</summary>{body}</details>'

def groups(data,key):
    return [(v,[r for r in data if r[key]==v]) for v in dict.fromkeys(r[key] for r in data)]

def ring(n,cx,cy,r,offset=-pi/2):
    return [(round(cx+r*cos(offset+2*pi*i/n),2),round(cy+r*sin(offset+2*pi*i/n),2)) for i in range(n)]

def graph(i):
    diamond=[(10,21),(49,21),(30,7),(30,35)]
    triangle=[(22,33),(48,33),(35,9)]
    points={
        1:ring(5,39,21,18)+[(39,21)],
        2:ring(5,35,22,17)+[(35,22),(57,2.8)],
        4:diamond,5:diamond+[(64,9),(64,33)],
        6:[(19,21),(55,21),(37,7),(37,35),(4,21),(70,21)],
        7:[(21,21),(57,21),(39,7),(39,35),(5,21)],
        8:[(8,21),(28,21),(48,21),(68,21)],9:[(25,21),(51,21)],
        10:[(5,21),(24,21),(52,21),(71,21)],11:[(16,21),(38,21),(60,21)],
        12:[(6+16*j,21) for j in range(5)],13:[(5,21),(21,21),(39,21),(55,21),(71,21)],
        14:triangle+[(5,33)],15:triangle+[(5,33),(65,33)],
        16:[(39,33),(67,33),(53,9),(22,33),(5,33)],17:triangle,
        18:ring(4,38,21,20,pi/4),19:ring(8,38,21,18,pi/8),
        20:ring(3,38,23,21)+ring(3,38,23,9),21:ring(3,38,23,21)+ring(3,38,23,9),
        22:ring(4,38,21,24,pi/4)+ring(4,38,21,10)
    }[i]
    edges = ''
    for a,b in shapes[i]['edges'].split():
        x,y = points[int(a)]
        u,v = points[int(b)]
        edges += f'M{x} {y}L{u} {v}'
    dots = ''.join(f'<circle cx="{x}" cy="{y}" r="2.8"/>' for x,y in points)
    return (f'<span class="diagram"><svg aria-hidden="true" viewBox="0 0 76 42">'
            f'<path d="{edges}" stroke="currentColor" stroke-width="1.5" fill="none"/>{dots}</svg>'
            f'{escape(shapes[i]["diagram"])}</span>')

family_keys=['seats','joins','midpoint','br','bi','wheels','diamonds','one','empty','paths','triangles','prisms','cycles']
families = []
def family(split, note, headers, records, extra=''):
    idx=len(families)
    assert sum(x[-1] for x in records)==sizes[idx], idx+1
    if idx<5:
        assert sizes[idx]==large['families'][idx]['types']
    by_pass = [(p,n) for p,n in zip(passes,rows[idx]) if n]
    extra += more(f'Original census passes · {len(by_pass)}', table(['First face','Types'],by_pass,f'family-{idx+1}'))
    families.append((split,f'<p>{note}</p>'+table(headers,records,family_keys[idx])+extra))

data=atlas['dodeca']
assert {f'{r["m"]},{r["u"]}':r['types'] for r in data} | {'bare':1} == large['families'][0]['subtotals']
family('Modified centers × seats',
       'Each row fixes the exact number of modified centers and ordinary cupola seats. The Atlas lists the bare dodecahedron separately from the zero-center, zero-seat cell.',
       ['Modified centers','Seats','Placements','Types'],
       [(str(x['m']),str(x['u']),x['placements'],x['types']) for x in sorted(data,key=lambda r:(r['m'],r['u']))]
       +[('Bare dodecahedron','—',0,1)])

join_names=['Partial seam','Aligned rectangles','Staggered rectangles','Alternating trapezoids','Decagonal antiprism']
joins=groups(atlas['joins'],'kind')
def join_row(label,items):
    return [label,sum(r['cores'] for r in items),*map(sum,zip(*(r['rows'] for r in items))),sum(r['types'] for r in items)]
def word(w):
    return '<code>'+w.replace('-','−')+'</code>'
join_heads=['Join','Cores','0 poles','1 pole','2 poles','Types']
join_rows=[join_row(label,items) for label,(_,items) in zip(join_names,joins)]
assert {f'{k},{p}':r[2+p] for (k,_),r in zip(joins,join_rows) for p in range(3)}==large['families'][1]['subtotals']
family('Join × restored poles',
       'The three pole columns count types by the number of restored polar tips. A partial seam has five positions. A zero keeps a shared edge, while + and − indicate a trapezoid facing the upper or lower cap.',
       join_heads,join_rows,
       more('All 22 partial seams',table(['Seam']+join_heads[1:],[join_row(word(r['word']),[r]) for r in joins[0][1]],'seams')))

midpoint=atlas['midpoint']
rules={'free':'Free','balance':'Balanced','cycles':'Directed cycles'}
def types(items):
    return sum(r['types'] for r in items)
cuts=[[str(k),len(items),*[types([r for r in items if r['rule']==rule]) for rule in rules],types(items)]
      for k,items in sorted(groups(midpoint,'k'))]
assert {r[0]:r[-1] for r in cuts}==large['families'][2]['subtotals']
family('Cuts × opening rule',
       'Each selected vertex becomes a pentagon. Of 82 cut patterns, 64 allow every subset of contacts to open, 17 impose a balance condition and one requires directed cycles. The three rule columns count types.',
       ['Cuts','Patterns',*rules.values(),'Types'],cuts,
       more('All 82 cut patterns',table(['Pattern','Cut vertices','Rule','Types'],
           [(str(r['n']),word(r['cut'] or '∅'),rules[r['rule']],r['types']) for r in midpoint],'patterns')))

for num,key,axis,label in [(4,'br','p','Restored poles'),(5,'bi','k','Cuts')]:
    data=atlas[key]
    cells=sorted(set((r['b'],r[axis]) for r in data))
    def selected(b,p):
        return [r for r in data if r['b']==b and r[axis]==p]
    combos=[(str(b),str(p),len(selected(b,p)),types(selected(b,p))) for b,p in cells]
    assert {f'{b},{p}':t for b,p,c,t in combos}==large['families'][num-1]['subtotals']
    bs=sorted({b for b,p in cells})
    matrix=[(str(p),*[types(selected(b,p)) for b in bs],types(items)) for p,items in sorted(groups(data,axis))]
    family('Bevels × '+label.lower(),
           f'Each cell counts types with exactly the indicated numbers of bevels and {label.lower()}. '
           +('A restored pole is a pentagon shrunk to a fivefold tip.' if num==4 else
             'A cut replaces one of the original twelve vertices with a pentagon. The cut count excludes pentagons created by other operations.'),
           [label]+[f'{b} bevel'+('s' if b!=1 else '') for b in bs]+['Types'],matrix,
           more(f'Core counts in all {len(cells)} nonempty cells',table(['Bevels',label,'Cores','Types'],combos,key+'-cores')))

def forms(key):
    data=atlas[key]
    audit=small['families'][key]
    by_shape=[]
    for k,items in sorted(groups(data,'shape')):
        record=[graph(k), len(items), len({r['template'] for r in items}),
                sum(len(r['cores']) for r in items),types(items)]
        assert record[2:]==[int(shapes[k][n]) for n in ['templates','cores','types']]
        by_shape.append(record)
    assert sum(r[2] for r in by_shape)==audit['templates']
    assert sum(r[3] for r in by_shape)==audit['cores']
    explanation=('The contact graph records which pentagons meet in a completed form. Restoring tips gives a core. Opening the allowed contacts gives a type. ')
    if len(data)!=audit['templates']:
        explanation+=f"The census further simplifies smaller tips and edges, grouping the {len(data)} Atlas forms into {audit['templates']} templates."
    else:
        explanation+='Each form here corresponds to one census template.'
    family('Contact graph × form',explanation,
           ['Contact graph','Forms','Templates','Cores','Types'],by_shape,
           more(f'All {len(data)} forms in Atlas order',table(['Form','Contact graph','Cores','Types'],
               [(str(r['n']),shapes[r['shape']]['diagram'],len(r['cores']),r['types']) for r in data],key+'-forms')))

forms('wheels')
family('Join × tip pattern',
       'Each of three positions keeps a shared edge (0) or inserts a trapezoid in one of two orientations (+ or −). The last join uses a belt of eight rectangles. Each tip pattern specifies a core.',
       ['Join','Cores','Types'],[(word(r['word']) if r['word']!='R' else 'Rectangle belt',len(r['cores']),r['types']) for r in atlas['diamonds']])
forms('one')
branches=groups(atlas['empty'],'branch')
family('Construction × variant',
       'Seven construction groups partition the 2,257 types. Every type has its own core. Some of the 650 census templates occur in more than one construction.',
       ['Construction','Variants','Types'],[(k,len(items),types(items)) for k,items in branches],
       more('All 16 construction variants',table(['Construction','Variant','Types'],
            [(r['branch'],r['part'] if r['branch']!=r['part'] else 'Only variant',r['types']) for r in atlas['empty']],'variants')))
forms('paths')
forms('triangles')
family('Starting face × construction',
       'These are the sixteen passes before B. Each starting face admits a bare right prism. The other columns count types with wall attachments and slabs.',
       ['First face','Bare prisms','Wall attachments','Slabs','Types'],[(r['seed'],*r['rows'],sum(r['rows'])) for r in atlas['prisms']])
family('Contact graph × template',
       'Each graph describes a completed template. A prism or antiprism here names the graph. The 53 types are distinguished by the allowed rectangle patterns up to symmetry.',
       ['Contact graph','Templates','Types'],[(graph(k),len(items),types(items)) for k,items in groups(atlas['cycles'],'shape')],
       more('All 12 templates',table(['Template','Contact graph','Types'],[(str(r['n']),shapes[r['shape']]['diagram'],r['types']) for r in atlas['cycles']],'cycle_forms')))

def entry(i,label,split,count,body,by_pass=False):
    number=fmt(count)
    if SITE:
        url=links.pass_start(label) if by_pass else links.home[i+1]
        number=links.anchor(url,number,'First type in '+label)
    return f'''<details class="entry"><summary class="grid">
        <span class="idx">{i+1:02}</span><span class="name">{label}</span>
        <span class="split">{split}</span><strong>{number}</strong><span class="chev" aria-hidden="true"></span>
        </summary><div class="inside">{body}</div></details>'''

def register(cols,items):
    return f'''<div class="register">
        <div class="grid labels"><span>№</span><span>{cols[0]}</span><span class="split">{cols[1]}</span><span>Types</span></div>
        {''.join(items)}
        <div class="grid grand"><span></span><span>Total</span><span class="split">{len(items)} {cols[2]}</span><strong>{total:,}</strong></div>
        </div>'''

construction=register(('Construction family','Subdivision','families'),
    [entry(i,names[i],split,sizes[i],body) for i,(split,body) in enumerate(families)])
pass_items=[]
for j,(p,w,n) in enumerate(zip(passes,ledger['angle_words'],totals)):
    contributing=[(name,r[j]) for name,r in zip(names,rows) if r[j]]
    angleword=' · '.join(str(x) for x in w)
    assert sum(r[1] for r in contributing)==n
    pass_items.append(entry(j,p,angleword,n,table(['Construction family','Types'],contributing,'pass-'+p),True))
original=register(('First face','Cyclic angle labels','passes'),pass_items)
summary=table(['Family','Before B','B','After B','Types'],
              [(name,sum(r[:16]),r[16],sum(r[17:]),sum(r)) for name,r in zip(names,rows)],'summary')
assert len(families)==13
for key,n in zip(('wheels','diamonds','one','no-contacts','paths','triangles','prisms','cycles'),range(5,13)):
    assert {p:r for p,r in zip(passes,rows[n]) if r}==small['families'][key]['passes']

css = """
:root{--paper:#f6f5f0;--ink:#182e33;--teal:#0a685e;--soft:#e9f3ef;--line:#d9dfdb;--muted:#53686a;--serif:Georgia,'Times New Roman',serif}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:15px/1.5 system-ui,-apple-system,sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1096px;margin:0 auto;padding:25px 36px 66px}
.brand,.controls,.switch,header,.diagram{display:flex;align-items:center}
.brand{gap:11px;color:var(--teal);letter-spacing:.15em;font-size:12px;text-transform:uppercase;font-weight:750}
.brand svg{height:37px;width:37px}
header{justify-content:space-between;gap:22px;padding:22px 0 25px;border-bottom:1px solid #b6c4bd}
h1,h2,p{margin:0}
h1,h2{font:normal clamp(32px,4vw,46px)/1.12 var(--serif);letter-spacing:-.035em}
header p{margin-top:9px;max-width:62ch;color:var(--muted)}
.stat{border-left:2px solid #bd7935;padding-left:24px;min-width:max-content}
.stat strong{display:block;font:normal clamp(34px,4vw,48px)/1.04 var(--serif);letter-spacing:-.035em;color:var(--teal)}
.stat small{display:block;font-size:13px;margin-top:5px;color:var(--muted)}
.controls{justify-content:space-between;gap:8px;margin:18px 0 12px}
.switch{border:1px solid #c6d3cb;background:white;border-radius:9px;overflow:hidden;padding:3px}
button{font:inherit;font-size:14px;cursor:pointer;border:none;padding:9px 14px;border-radius:6px;background:none;color:var(--teal);font-weight:600}
button:hover{background:var(--soft)}
button[aria-pressed=true]{background:var(--teal);color:white}
button:focus-visible,summary:focus-visible,.scroll:focus-visible{outline:3px solid #c98943;outline-offset:-3px}
.guide,.intro{font-size:14px;color:var(--muted);margin:0 0 14px}
.intro{max-width:90ch}
.register{border:1px solid #cdd6cf;border-radius:12px;overflow:hidden;background:white}
.grid{display:grid;grid-template-columns:32px 1.7fr 1fr 135px 16px;align-items:center;column-gap:12px;padding:13px 20px}
.grid>:nth-child(4){text-align:right}
.labels{font-size:11px;letter-spacing:.1em;text-transform:uppercase;background:#e8ece6;color:#465d5d;font-weight:700;padding-block:10px}
.entry,.grand{border-top:1px solid var(--line)}
.name{font-weight:580}
.idx{color:var(--muted);font:14px/1.4 var(--serif)}
.entry .split{font-size:13px;color:var(--muted)}
.entry strong{font-size:16px;letter-spacing:.005em}
.grand{background:#173e40;color:white;font-weight:650}
.grand strong{font-size:18px}
.grand .split{font-size:13px;font-weight:400;color:#c4dfd8}
summary{cursor:pointer;list-style:none}
summary::-webkit-details-marker{display:none}
.entry>summary:hover{background:#f3f8f5}
.entry[open]>summary{background:var(--soft);color:#094f4a}
.chev{border:solid var(--teal);border-width:0 1.6px 1.6px 0;width:8px;height:8px;justify-self:center;transform:rotate(45deg);margin-bottom:4px}
.entry[open] .chev{transform:rotate(225deg);margin-bottom:-3px}
.inside{padding:18px 46px 18px 64px;background:#fcfdfb}
.inside p{max-width:83ch;font-size:14px;margin:0 0 14px;color:#455e60}
.more{font-size:14px;margin:8px 0}
.more summary{display:flex;gap:8px;align-items:center;color:var(--teal);font-weight:620;padding:6px 0}
.more summary:before{content:'+';font-size:18px;font-weight:400;width:14px}
.more[open] summary:before{content:'−'}
.scroll{overflow-x:auto;margin:0 0 12px;border-radius:7px;border:1px solid var(--line);background:#fff}
table{border-collapse:collapse;width:100%;font-size:14px}
th,td{padding:8px 13px;text-align:right;line-height:1.38;border-bottom:1px solid #e6ebe6}
th:first-child{text-align:left}
thead th{background:#eef1ed;color:#3e5659;font-size:13px;font-weight:600}
tbody th{font-weight:480}
tbody tr:hover{background:#f6f7f1}
tbody td:last-child{font-weight:630}
tfoot th,tfoot td{font-weight:700;background:#e7f1ed;color:#084e48;border:0}
code{font:15px ui-monospace,monospace;letter-spacing:.075em;white-space:nowrap}
.diagram{gap:10px}
.diagram svg{width:60px;flex-shrink:0;color:var(--teal);fill:var(--teal)}
section.end{margin-top:30px;padding-top:22px;border-top:1px solid #b6c4bd}
h2{font-size:29px;margin-bottom:14px}
.checks{display:grid;grid-template-columns:repeat(3,1fr);gap:25px}
.checks p{color:var(--muted);font-size:14px}
.checks b{display:block;color:var(--ink);margin-bottom:5px;font-size:15px}
#byPass .entry .split{font-size:12px;line-height:1.4}
#byPass .grid{grid-template-columns:32px 1fr 1.7fr 135px 16px}
[hidden]{display:none!important}
@media(max-width:820px){
main{padding:22px 20px 42px}
.grid,#byPass .grid{grid-template-columns:24px 1fr 114px 12px;column-gap:10px;padding:11px 16px}
.grid strong,.labels>:nth-child(4){grid-row:1;grid-column:3}
.grid .split{grid-column:2;grid-row:2}
.grid .chev{grid-column:4;grid-row:1/3}
.labels .split,.grand .split{display:none}
.inside{padding:14px 20px}
.checks{grid-template-columns:1fr;gap:16px}
}
@media(max-width:620px){
body{font-size:14px}
main{padding:15px 12px 35px}
header{display:block;padding-block:16px}
header p{margin-top:7px}
.stat{min-width:0;display:flex;align-items:center;gap:13px;margin-top:17px;padding-left:11px}
.stat strong{font-size:31px}
.stat small{margin-top:0;line-height:1.4}
.grid,#byPass .grid{grid-template-columns:18px minmax(0,1fr) 85px 10px;gap:4px 6px;padding:11px 9px}
.grid .split{grid-column:2/4}
.entry strong,.grand strong{font-size:14px}
.entry .split,.idx{font-size:12px}
.name{line-height:1.3;font-size:14px}
.controls{margin:13px 0 11px}
button{font-size:13px;padding:8px 7px}
.guide,.intro,.inside p{font-size:13px}
.inside{padding:12px 8px}
th,td{padding:8px 6px}
th,td{overflow-wrap:normal}
.scroll th:last-child,.scroll td:last-child{position:sticky;right:0;box-shadow:-1px 0 0 var(--line)}
.scroll tbody td:last-child{background:white}
.guide:after{content:' Swipe wide tables sideways.'}
thead th{font-size:12px}
table{font-size:13px}
.diagram{display:block}
.diagram svg{display:block;width:54px;margin-bottom:3px}
.scroll{border-right:2px solid #cdd9d2}
}
@media print{
body{background:white;color:black}
main{max-width:none;padding:0}
.controls,.guide,.more{display:none}
.entry,[open]>summary,h2,thead{break-after:avoid}
.entry[open]{break-after:auto}
.scroll{overflow:visible}
tr{break-inside:avoid}
.grand{background:#fff;color:#000}
.inside{padding:8px}
.grid{padding:8px}
}
"""

js = """
const panels=[document.querySelector('#byFamily'),document.querySelector('#byPass')];
const buttons=[...document.querySelectorAll('[aria-controls]')], expand=document.querySelector('#expand');
const entries=()=>[...panels.find(el=>!el.hidden).querySelectorAll('details.entry')];
function sync(){
    expand.textContent=entries().every(el=>el.open)?'Collapse all':'Expand all';
}
buttons.forEach((btn,i)=>btn.addEventListener('click',()=>{
    panels.forEach((panel,k)=>{panel.hidden=k!==i;buttons[k].setAttribute('aria-pressed',String(i===k));});
    sync();
}));
expand.addEventListener('click',()=>{
    const open=!entries().every(el=>el.open);
    entries().forEach(el=>el.open=open);
    sync();
});
document.querySelectorAll('details.entry').forEach(el=>el.addEventListener('toggle',sync));
sync();
"""
infinite = ''
if SITE:
    css += '\n' + (ROOT/'research/parquet_classification.css').read_text()
    js += '\n' + (ROOT/'research/parquet_classification.js').read_text()
    infinite = '''<section id="infinite-index" aria-labelledby="infinite-title">
<div class="infinite-heading"><h2 id="infinite-title">Infinite</h2><p>Every integer <i>n</i> ≥ 3</p></div>
<div class="infinite-links">
<a data-kind="prism" href="infinite.html#prism-3"><span>Prism</span></a>
<a data-kind="antiprism" href="infinite.html#antiprism-3"><span>Antiprism</span></a>
<a data-kind="end" href="infinite.html#end-3"><span>End piece</span></a>
<a data-kind="middle" href="infinite.html#middle-3"><span>Middle piece</span></a>
</div></section>'''
html=f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Complete classification · Parquet Atlas</title><style>{css}</style></head>
<body><main>
<div class="brand"><svg viewBox="0 0 40 40" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.65">
<path d="M20 2 37 14 31 34 9 34 3 14Z M20 2V11 M37 14 29 17 M31 34 25 27 M9 34 15 27 M3 14 11 17"/>
<path fill="#d9ebe4" d="M20 11 29 17 25 27 15 27 11 17Z"/></svg>Parquet Atlas</div>
<header><div><h1>Complete classification</h1>
<p>The {'Atlas' if SITE else 'finite census'} counts convex parquet polyhedra by their angle-labelled face maps. Mirror images count once.</p></div>
<div class="stat"><strong>{total:,}</strong><small>{'finite types in 13 families' if SITE else 'types in 13 construction families'}</small></div></header>
{infinite}
<nav class="controls" aria-label="Choose classification">{'<h2>Finite census</h2>' if SITE else ''}<div class="switch">
<button aria-controls="byFamily" aria-pressed="true">13 families</button>
<button aria-controls="byPass" aria-pressed="false">28 face passes</button></div>
<button id="expand">Expand all</button></nav>
<section id="byFamily" aria-label="Construction families">
<p class="guide">Select a family to see its subdivisions. The final column counts types. Forms, templates and cores describe intermediate choices.</p>
{construction}</section>
<section id="byPass" aria-label="First-face census" hidden>
<p class="intro">Each type belongs to the first pass in this order whose face occurs on it. The labels follow the angles around the face, with <i>k</i> denoting 180° − 360°/<i>k</i>. Select a pass to see the contributing families.</p>
{more('Compare all families before, in and after pass B',summary)}{original}</section>
<section class="end"><h2>{'Checks on the finite census' if SITE else 'How the counts agree'}</h2>
<div class="checks">
<p><b>Five large families</b>All {large['roundTrips']:,} indexed choices returned to their starting indices after decoding and encoding. The separate bare dodecahedron brings the subtotal to {large['total']:,}.</p>
<p><b>Eight smaller families</b>Reconstructing the {small['regenerated_ordinary_maps']:,} ordinary maps and {small['regenerated_early_maps']:,} early maps recovered all {small['distinct']:,} expected identifiers with no omissions, extras or duplicates.</p>
<p><b>First-face census</b>The 16 passes before B contribute {sum(totals[:16]):,} types, pass B contributes {totals[16]:,}, and the 11 later passes contribute {sum(totals[17:]):,}. All 28 pass totals match the census.</p>
<p><b>One owner per core</b>After separating the dodecahedra and the early passes, 7,322 ordinary cores account for 30,354,258 types. Every core has a unique family and its type count agrees with the census.</p>
<p><b>Individual maps</b>All 66,948 later maps matched their census identifiers, including 2,265 also checked in the smaller families. With the early and smaller pass-B cases this covers 120,825 distinct maps.</p>
<p><b>Symmetries</b>Independent Burnside counts reproduce all eight populated center and seat cells, all five rotunda join totals and all thirteen midpoint cut counts. Direct opening counts reproduce the two beveled families.</p>
</div>
{more('What the completeness check covers','<p>The Atlas agrees with the recorded finite census. A type keeps maximal faces, incidences and corner angles. Varying lengths within that map adds no types. The four standard infinite families are excluded. They are regular-faced prisms and antiprisms, and the end and middle pieces obtained by cutting antiprisms parallel to their bases.</p><p>In the five largest families every parameter choice was tested for the presence of a mixed B pentagon. Direct pass-B map checks include representative cases. The audit relies on the original geometric classification and does not verify every 3D realization.</p>')}
</section></main><script>{js}</script></body></html>'''
target=ROOT/'output/parquet-atlas-classification.html'
if SITE:
    target=links.dist/'classification.html'
    html=html.replace('<title>', '<meta name="theme-color" content="#f6f9fb"><script src="theme.js"></script><title>')
    html=html.replace('</head>', '<link rel="stylesheet" href="face-filters.css?v=infinite1"><link rel="stylesheet" href="theme.css"><link rel="stylesheet" href="infinite-index.css"></head>')
    scripts = ['face-index.js', 'face-filters.js?v=infinite1', 'infinite-geometry.js', 'infinite-common.js',
               'face-blocks.js', 'filtered-classification.js?v=infinite1']
    html=html.replace('</body>', ''.join(f'<script src="{s}"></script>' for s in scripts)+'</body>')
    html=html.replace('The four standard infinite families are excluded.', 'The four families in Infinite are separate from this count.')
    html=html.replace("panels.find(el=>!el.hidden).querySelectorAll","(panels.find(el=>!el.hidden)||panels[0]).querySelectorAll")
    html=html.replace("querySelectorAll('details.entry')];","querySelectorAll('details.entry:not(.ff-zero)')];")
    html=html.replace('<style>', '<link rel="icon" href="mark.svg"><style>')
    start=html.index('<div class="brand">')
    html=html[:start]+'''<div class="mast"><a class="brand" href="./"><img src="mark.svg" width="36" height="38" alt="">Parquet Atlas</a><a class="viewer" href="./" id="viewer">3D viewer</a></div>'''+html[html.index('<header>',start):]
    html=html.replace('Select a family to see its subdivisions. The final column counts types. Forms, templates and cores describe intermediate choices.',
        'Expand a family to see its subdivisions. Select a row or a blue count to open the first matching type in 3D.')
    html=html.replace('Select a pass to see the contributing families.', 'Expand a pass to see the contributing families. Select a count to open its first matching type in 3D.')
target.write_text(html,encoding='utf-8')
print(f'{target} · {len(families)} families · {len(passes)} passes · {total:,} types')
