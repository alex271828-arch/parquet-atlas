"""Build the self-contained pass B pentagon-contact catalogue from the reconciled ledgers."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import gzip
import json
import math
from pathlib import Path

import igraph
import networkx as nx
import numpy as np

from parquet_sixty_43334_194_intrinsic import archive_records, archived
from parquet_sixty_43443_remaining_families import symmetries
from parquet_sixty_q27_core_geometry import CoreTopology

OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-pass-b-union'
SUPPORTS = ('free intrinsic supports', 'mandatory openings only', 'coupled splits only',
            'coupled splits and mandatory openings', 'icosahedral circulation')


def intrinsic_class(key):
    item = archived(key)
    if item is None:
        return 4
    coupled = any(a != b for a, b in item['separator_pairs'])
    return 2 * coupled + bool(item['positive_clauses'])


def component_name(g):
    n = len(g)
    if n == 2:
        return 'edge'
    if n == 3 and g.number_of_edges() == 3:
        return 'triangle'
    if n == 4 and sorted(dict(g.degree).values()) == [1,2,2,3]:
        return 'paw'
    if n == 4 and sorted(dict(g.degree).values()) == [2,2,3,3]:
        return 'diamond'
    if n == 4 and g.number_of_edges() == 6:
        return 'tetrahedron'
    if n >= 4 and nx.is_isomorphic(g, nx.wheel_graph(n)):
        return f'{n - 1}-rim wheel'
    if n == 12 and nx.is_isomorphic(g, nx.icosahedral_graph()):
        return 'icosahedron'
    if all(d == 2 for _, d in g.degree):
        return f'{n}-cycle'
    if max(dict(g.degree).values()) == 2:
        return f'{n}-vertex path'
    return f'{n}-vertex component'


def component_positions(g, name):
    """Give wheels a regular rim. Choose legible planar positions for the other small blocks."""
    nodes = sorted(g)
    n = len(nodes)
    if n == 2:
        return dict(zip(nodes, [(0., .45), (1., .45)]))
    if name.endswith('wheel') and n >= 5:
        hub = next(v for v in g if g.degree[v] == n - 1)
        cycle = nx.cycle_basis(g.subgraph(set(g) - {hub}))[0]
        cycle = cycle[cycle.index(min(cycle)):] + cycle[:cycle.index(min(cycle))]
        if cycle[-1] < cycle[1]:
            cycle = cycle[:1] + cycle[:0:-1]
        p = {v: (math.sin(2 * math.pi * i / len(cycle)), -math.cos(2 * math.pi * i / len(cycle)))
             for i, v in enumerate(cycle)}
        return {hub: (0., 0.), **p}
    _, embedding = nx.check_planarity(g)
    candidates = [nx.planar_layout(g), nx.kamada_kawai_layout(g)]
    if n >= 4 and nx.node_connectivity(g) >= 3:
        faces = set()
        for a, b in embedding.edges:
            outer = embedding.traverse_face(a, b)
            m = min(outer)
            ring = tuple(outer[outer.index(m):] + outer[:outer.index(m)])
            if ring in faces:
                continue
            faces.add(ring)
            # Tutte's barycentric embedding with a convex boundary.
            lap = nx.laplacian_matrix(g, nodelist=nodes).toarray().astype(float)
            rhs = np.zeros((n, 2))
            for i, v in enumerate(ring):
                j = nodes.index(v)
                lap[j, :] = 0
                lap[j, j] = 1
                rhs[j] = (math.sin(2*math.pi*i/len(ring)), -math.cos(2*math.pi*i/len(ring)))
            candidates.append(dict(zip(nodes, np.linalg.solve(lap, rhs))))
    edges = list(g.edges)
    def quality(p):
        def cross(a, b, c):
            u, v = p[b] - p[a], p[c] - p[a]
            return u[0]*v[1] - u[1]*v[0]
        crossings = sum(cross(a,b,c)*cross(a,b,d) < -1e-12 and cross(c,d,a)*cross(c,d,b) < -1e-12
                        for (a,b),(c,d) in combinations(edges,2) if len({a,b,c,d})==4)
        distances = [np.linalg.norm(p[a]-p[b]) for a,b in combinations(nodes,2)]
        clearance = []
        for v in nodes:
            for a,b in edges:
                if v in (a,b):
                    continue
                u=p[b]-p[a]
                t=np.clip(np.dot(p[v]-p[a],u)/np.dot(u,u),0,1)
                clearance.append(np.linalg.norm(p[v]-p[a]-t*u))
        return (-crossings, min(min(distances), min(clearance, default=1.)) / max(distances))
    # Expanding crowded interiors gives clearer labels on dense Schlegel diagrams.
    # Recheck the crossings and clearance after each distortion of the positions.
    original = list(candidates)
    for layout in original:
        center = np.mean(list(layout.values()), axis=0)
        for exponent in (.45, .7):
            candidates.append({v: center + (p-center)*max(np.linalg.norm(p-center),1e-8)**(exponent-1)
                               for v,p in layout.items()})
    return max(candidates, key=quality)


def analyse_graph(item):
    n, edges = item['pentagons'], item['canonical_edges']
    g = nx.Graph()
    g.add_nodes_from(range(n))
    g.add_edges_from(edges)
    assert g.number_of_edges() == item['sites'] and all(g.degree[v] for v in g)
    components = [g.subgraph(v) for v in sorted(nx.connected_components(g),key=lambda s:(-len(s),min(s)))]
    names = [component_name(c) for c in components]
    if not names:
        title = 'Empty contact graph'
    elif names == ['5-rim wheel'] * 2:
        title = 'Two pentagonal wheels'
    elif names == ['5-rim wheel']:
        title = 'Pentagonal wheel'
    elif len(names) <= 3 and all('component' not in x for x in names):
        title = ' + '.join(names).capitalize()
    else:
        title = f"{n} pentagons · {item['sites']} sites"
    columns = max(1,min(len(components), 3))
    rows = math.ceil(len(components) / columns)
    points = [None] * n
    for i, (c, name) in enumerate(zip(components, names)):
        positions = component_positions(c, name)
        xy = np.array(list(positions.values()))
        cmin, cmax = xy.min(axis=0), xy.max(axis=0)
        width, height = 600 / columns, 290 / rows
        scale = min((width - 44) / max(.001, cmax[0]-cmin[0]), (height-40) / max(.001,cmax[1]-cmin[1]))
        offset = np.array([width*(.5+i%columns), height*(.5+i//columns)])
        for v, coord in positions.items():
            points[v] = [round(x, 2) for x in offset + scale*(np.asarray(coord)-(cmin+cmax)/2)]
    key=sha256(json.dumps([n,edges],separators=(',',':')).encode()).hexdigest()
    graph_order=igraph.Graph(n=n,edges=edges).count_automorphisms()
    return dict(id='G-'+key[:8], title=title, n=n, edges=edges, points=points, components=len(components),
                automorphisms=graph_order)


def dataset():
    def read(name):
        return json.loads((OUT/name).read_bytes())
    graphs = read('contact-atlas.json')
    fibres = read('ordinary-core-union.json')
    marks = read('q27-marks.json')
    summaries = read('q27-structure.json')
    dodeca = read('dodecahedral-chapter.json')
    with gzip.open(OUT/'residual-core-codes.json.gz','rt') as stream:
        codes = json.load(stream)
    records = archive_records()
    groups, members = [], set()
    support_counts = defaultdict(Counter)
    host = {tuple(e) for e in graphs['icosahedron_edges']}
    for item in graphs['classes']:
        group = analyse_graph(item)
        group.update(types=item['pass_types'], q27=item['q27_types'], cores=[], embedding=item['ico_embedding'])
        assert all(tuple(sorted((group['embedding'][u],group['embedding'][v]))) in host for u,v in group['edges'])
        assert group['components'] == item['components']
        for key in sorted(item['cores'], key=lambda k:(-fibres['fibers'][k]['types'],k)):
            assert key not in members
            members.add(key)
            f = fibres['fibers'][key]
            q27 = f['disjoint_counts'].get('Q27',0)
            m = marks['cores'].get(key)
            assert (m['types'] if m else 0) == q27
            topo = CoreTopology(tuple(map(tuple,codes[key])))
            assert len(topo.optional) == len(group['edges'])
            # With at most one site the induced permutation action is trivial.
            order = 1 if len(topo.optional) < 2 else len(symmetries(topo,sorted(topo.optional)))
            category = None
            if q27:
                src = records[key][0]
                expected = src.get('automorphism_action_size')
                if expected is None:
                    expected = len(src['automorphism_fixed_counts'])
                assert order == expected and m['facets']==len(topo.faces)
                category = intrinsic_class(key)
                support_counts[SUPPORTS[category]].update(cores=1,types=q27)
            group['cores'].append([key,len(topo.faces),f['types'],order,category,q27])
        assert sum(c[2] for c in group['cores']) == group['types']
        assert sum(c[5] for c in group['cores']) == group['q27']
        groups.append(group)
    assert members == set(fibres['fibers']) == set(codes)
    assert len({g['id'] for g in groups}) == graphs['graph_classes'] == 101
    assert sum(g['types'] for g in groups) == graphs['pass_types'] == fibres['residual_types']
    assert sum(g['q27'] for g in groups) == summaries['catalogue_types']
    assert support_counts == summaries['intrinsic_classes']
    assert sum(g['q27']>0 for g in groups) == graphs['q27_classes'] == 83
    assert sum(g['components']==1 for g in groups) == 56
    rows = sorted(dodeca['ordinary_by_face_decorations'].values(),
                  key=lambda z:(z['collapsed'],z['cupolas'],z['cut']))
    strata = [[r['collapsed'],r['cupolas'],r['cut'],r['types']] for r in rows]
    modes = [dodeca['ordinary_count'], dodeca['single_center_modes'],
             dodeca['exceptional_counts']['antipodal_cupola'],dodeca['exceptional_counts']['two_centers']]
    assert sum(modes)==dodeca['distinct_types'] and sum(r[-1] for r in strata)==modes[0]
    return dict(groups=groups,supports=SUPPORTS,total=fibres['all_types'],residual=graphs['pass_types'],
                dodeca=sum(modes),modes=modes,strata=strata,cores=len(members))


PAGE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Pass B · Catalogue of closed parquet polyhedra</title>
<style>
:root{color-scheme:light;--ink:#182e31;--muted:#4a6668;--paper:#f8f7f2;--line:#ccd6d1;--teal:#066665;--pale:#e6f0eb;--font:"Inter","Helvetica Neue",Arial,sans-serif}
*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font:15px/1.48 var(--font)}button,input,select{font:inherit;color:inherit}button{cursor:pointer}h1,h2,h3,p{margin:0}h1,h2{font-family:"STIX Two Text",Georgia,serif;font-weight:500;line-height:1.1}h1{font-size:clamp(32px,4vw,57px)}h2{font-size:clamp(27px,3vw,39px)}h3{font-size:20px}small{font-size:12px}a{color:var(--teal)}header,main,footer{max-width:1390px;margin:auto;padding:0 4vw}header{padding-top:35px;padding-bottom:24px;border-bottom:1px solid var(--line)}header p{margin-top:11px;color:var(--muted)}main{display:grid;grid-template-columns:minmax(240px,28%) 1fr;gap:clamp(20px,3.9vw,64px);padding-top:27px;padding-bottom:32px}aside{min-width:0}label{display:block;font-weight:650}input,select{min-height:38px;border:1px solid #9db1ab;border-radius:5px;background:#fff;padding:7px 10px}input{width:100%;margin-top:5px}select{max-width:100%}.sort{display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin:13px 0 8px}.sort label{font-weight:500}#results,.muted{color:var(--muted)}#results{font-size:13px}.nav{display:grid;max-height:69vh;overflow:auto;border-block:1px solid var(--line);margin-top:7px}.row{padding:11px 10px;text-align:left;background:transparent;border:0;border-bottom:1px solid var(--line);display:grid;gap:3px}.row strong{font-size:15px;font-weight:620}.row small{color:var(--muted)}.row[aria-current=true]{background:#e0eeea;border-left:4px solid var(--teal);padding-left:6px}.row:hover,.corebtn:hover{background:var(--pale)}:focus-visible{outline:3px solid #a64e11;outline-offset:-1px}article{min-width:0}.meta{margin:3px 0 9px;font:13px/1.4 ui-monospace,monospace;color:var(--teal)}.fig{padding:3px 10px 9px;margin:18px 0 7px;background:#eff3ed;border:1px solid var(--line);border-radius:8px}.fig svg{width:100%;height:clamp(200px,27vw,321px);display:block}.edge{stroke:#647d75;stroke-width:2.5}.edge.on{stroke:#ae4c20;stroke-width:4}.vertex{cursor:pointer}.vertex circle{fill:#faf8ee;stroke:#265a52;stroke-width:2}.vertex.on circle{fill:#295b52}.vertex.on text{fill:white}.vertex text{fill:#193c37;font:600 13px var(--font);pointer-events:none}.fig figcaption{padding:0 8px;color:var(--muted);font-size:13px}.stats{display:flex;gap:clamp(12px,2.7vw,40px);flex-wrap:wrap;margin-top:15px}.stats span{color:var(--muted);font-size:13px}.stats b{display:block;font-size:22px;color:var(--ink);font-weight:600}.adj{font-size:13px;margin-top:8px}.adj summary{cursor:pointer;color:var(--teal);width:fit-content}.adj pre{white-space:pre-wrap;font-size:13px}.corehead{display:flex;justify-content:space-between;align-items:baseline;gap:9px;flex-wrap:wrap;margin-top:20px}.corehead small{color:var(--muted)}.tablebox{max-height:270px;overflow:auto;border-block:1px solid var(--line);margin-top:8px}table{width:100%;border-collapse:collapse;font-size:14px;text-align:left;font-variant-numeric:tabular-nums}th,td{padding:6px 9px;border-bottom:1px solid var(--line)}th{font-size:12px;font-weight:550;color:var(--muted);position:sticky;top:0;background:var(--paper);z-index:1}.num{text-align:right}code{font-family:ui-monospace,monospace;font-size:12px}.corebtn{font:13px ui-monospace,monospace;color:var(--teal);padding:5px 4px;border:none;background:transparent;text-decoration:underline;text-underline-offset:3px}.chosen{background:var(--pale)}.detail{padding:13px 0;border-bottom:1px solid var(--line)}.detail code{display:block;overflow-wrap:anywhere;margin-top:3px}.detail p{margin-top:5px}.notes{margin-top:15px;color:var(--muted);font-size:14px;max-width:78ch}.notes p+p{margin-top:6px}footer{padding-top:10px;padding-bottom:28px;color:var(--muted);border-top:1px solid var(--line);font-size:13px}footer a{margin-right:12px}#empty{padding:25px 0}
@media(max-width:760px){header{padding-top:20px}main{grid-template-columns:1fr;gap:25px;padding-top:18px}.nav{max-height:174px}.sort{margin-top:6px}.fig svg{height:230px}.stats{gap:10px 20px}.tablebox{max-height:235px}th,td{padding:6px 3px}}
.chapter{max-width:1390px;margin:0 auto;padding:19px 4vw 0}.chapter details{border:1px solid var(--line);border-radius:6px;padding:12px 16px;background:#eff3ed}.chapter summary{cursor:pointer;font-weight:650}.chapter table{max-width:670px}.chapter p{max-width:94ch;margin:7px 0}.chapter h2{margin:22px 0 5px}.chapter .inside{font-size:14px;margin:10px 0;max-height:260px;overflow:auto}.pager{display:flex;align-items:center;gap:10px;margin-top:6px}.pager button{border:1px solid var(--line);background:white;border-radius:4px;padding:2px 8px}.pager button:disabled{opacity:.42}.filterGrid{display:flex;gap:8px;flex-wrap:wrap}.filterGrid label{font-size:12px}.filterGrid select{font-size:14px;margin:3px 0 10px;display:block}h1{letter-spacing:-.025em}footer a{display:inline-block}
</style></head><body><header><h1>Pass B catalogue</h1><p id="summary"></p></header>
<section class="chapter"><details id="dodeca"><summary>Decorated dodecahedra · <span id="dcount"></span> types</summary><p>Every type in this chapter carries T22 or Q25. Each is a singleton under ordinary edge contraction. The construction organizes them by the choices on a single dodecahedron.</p><div id="modes"></div><details><summary>Ordinary decorations by collapsed panels and cupola seats</summary><div class="inside"><table><thead><tr><th>Collapsed panels</th><th>Cupola seats</th><th>Cut crowns</th><th>Types</th></tr></thead><tbody id="strata"></tbody></table></div></details></details>
<h2>Contact graphs of the remaining cores</h2><p id="remaining"></p><details><summary>Which graphs occur?</summary><p>The 56 connected graphs are all the connected induced subgraphs of the icosahedron on at least two vertices. The 44 disconnected nonempty graphs consist of two components, each among the nine connected induced subgraphs of a pentagonal wheel on at least two vertices. The only missing pair is a triangle with a paw (a triangle with a pendant edge). The empty graph completes the list of 101.</p></details></section>
<main><aside><label for="search">Find a graph or core</label><input id="search" type="search" placeholder="Graph name, graph ID or core hash" spellcheck="false" autocomplete="off">
<div class="filterGrid"><label for="scope">Types shown<select id="scope"><option value="pass">All pass B types</option><option value="q27">Carrying Q27</option></select></label><label for="components">Components<select id="components"><option value="all">Any number</option><option value="0">Empty graph</option><option value="1">One</option><option value="2">Two</option></select></label></div><div class="sort"><label for="sort">Sort by</label><select id="sort"><option value="types">Number of types</option><option value="cores">Number of cores</option><option value="edges">Number of sites</option><option value="automorphisms">Graph group order</option></select></div>
<span id="results" aria-live="polite"></span><nav class="nav" id="list" aria-label="Contact graphs"></nav></aside>
<article id="panel"><div class="meta" id="gid"></div><h2 id="title"></h2><div class="stats" id="stats"></div>
<figure class="fig"><svg id="graph" viewBox="0 0 600 290" aria-label="Contact graph with numbered pentagons"></svg><figcaption id="caption"></figcaption></figure>
<details class="adj"><summary>Canonical adjacency list</summary><pre id="adjacency"></pre><p id="embedding"></p></details>
<div class="corehead"><h3>Ordinary cores</h3><small id="coreOrder"></small></div><div class="tablebox"><table><thead><tr><th>Core ID</th><th class="num">Facets</th><th class="num">Site action order</th><th class="num">Pass B types</th><th class="num">Carrying Q27</th></tr></thead><tbody id="rows"></tbody></table></div><div class="pager"><button id="prev" type="button">Previous</button><small id="pages"></small><button id="next" type="button">Next</button></div>
<div class="detail"><strong>Selected core</strong><code id="fullhash"></code><p id="support"></p></div>
<div class="notes"><p>A node is a pentagon incident to an opening site. An edge joins the two pentagons meeting at that site. Select a node to read its neighbors.</p>
<p>The graph group order counts abstract contact graph symmetries. The site action order counts the distinct permutations of the opening sites induced by symmetries of the full angle-labelled core. The last column counts the members of each core family that carry a physical Q27 marking. A type with several Q27 markings counts once.</p></div></article>
<div id="empty" hidden>No matching graph or core. Try a shorter hash or a graph name.</div></main>
<footer>Catalogue evidence &nbsp; <a href="contact-atlas.json">Graph classes</a><a href="ordinary-core-union.json">Pass B core counts</a><a href="dodecahedral-chapter.json">Dodecahedral families</a><a href="q27-marks.json">Core counts</a><a href="q27-structure.json">Opening rules</a></footer>
<script id="payload" type="application/json">@@DATA@@</script>
<script>
'use strict';
const data=JSON.parse(document.querySelector('#payload').textContent), byId=new Map(data.groups.map(g=>[g.id,g]));
const el=id=>document.getElementById(id), fmt=n=>n.toLocaleString('en-US'), svgNS='http://www.w3.org/2000/svg';
let group,selected,highlight=null,page=0;const pageSize=40;
const subset=()=>el('scope').value==='q27', totalFor=g=>subset()?g.q27:g.types;
const coresFor=g=>subset()?g.cores.filter(c=>c[5]>0).sort((a,b)=>b[5]-a[5]||a[0].localeCompare(b[0])):g.cores;
el('dcount').textContent=fmt(data.dodeca);
el('modes').textContent=['ordinary decorations','single-center modifications','modifications with an antipodal cupola','two-center modifications'].map((s,i)=>fmt(data.modes[i])+' '+s).join(' · ');
data.strata.forEach(row=>{const tr=document.createElement('tr');row.forEach(n=>{tr.insertCell().textContent=fmt(n);});el('strata').append(tr);});
el('remaining').textContent=fmt(data.groups.length)+' graph classes · '+fmt(data.cores)+' ordinary cores · '+fmt(data.residual)+' distinct closed types. Each contact graph indexes cores with the same pentagon adjacency.';
el('summary').textContent=fmt(data.total)+' distinct closed parquet polyhedron types with a face of type B = (3,6,6,6,6), after the earlier face passes.';
function startState(){const s=new URLSearchParams(location.hash.slice(1));if(s.get('scope')==='q27')el('scope').value='q27';group=byId.get(s.get('graph'))||data.groups[0];selected=group.cores.find(c=>c[0]===s.get('core'))||group.cores[0];}
function stateLink(){const s=new URLSearchParams({graph:group.id,core:selected[0],scope:el('scope').value});history.replaceState(null,'','#'+s.toString());}
function stat(number,label){const span=document.createElement('span'),b=document.createElement('b');b.textContent=fmt(number);span.append(b,label);return span;}
function search(){return el('search').value.trim().toLowerCase();}
function renderList(){const q=search(),choice=el('sort').value;
 const groups=data.groups.filter(g=>totalFor(g)>0&&(el('components').value==='all'||g.components===Number(el('components').value))&&(g.title.toLowerCase().includes(q)||g.id.toLowerCase().includes(q)||coresFor(g).some(c=>c[0].startsWith(q))));
 const value=g=>choice==='types'?totalFor(g):choice==='cores'?coresFor(g).length:Array.isArray(g[choice])?g[choice].length:g[choice];groups.sort((a,b)=>value(b)-value(a)||b.types-a.types||a.id.localeCompare(b.id));
 el('list').replaceChildren();el('results').textContent=fmt(groups.length)+(groups.length===1?' graph':' graphs');
 el('panel').hidden=!groups.length;el('empty').hidden=!!groups.length;if(!groups.length)return;
 if(!groups.includes(group)){group=groups[0];selected=coresFor(group)[0];highlight=null;} if(!coresFor(group).includes(selected))selected=coresFor(group)[0];
 const match=q&&coresFor(group).find(c=>c[0].startsWith(q));if(match)selected=match;
 groups.forEach(g=>{const b=document.createElement('button');b.type='button';b.className='row';b.setAttribute('aria-current',String(group===g));const strong=document.createElement('strong'),sm=document.createElement('small');strong.textContent=g.title;sm.textContent=fmt(totalFor(g))+' types · '+fmt(coresFor(g).length)+(coresFor(g).length===1?' core':' cores')+' · '+g.id;b.append(strong,sm);b.onclick=()=>{group=g;selected=coresFor(g).find(c=>q&&c[0].startsWith(q))||coresFor(g)[0];page=0;highlight=null;renderList();};el('list').append(b);});renderPanel();}
function svg(tag,attrs){const n=document.createElementNS(svgNS,tag);for(const[k,v]of Object.entries(attrs))n.setAttribute(k,String(v));return n;}
function neighbors(v){return group.edges.filter(e=>e.includes(v)).map(e=>e[0]===v?e[1]:e[0]).sort((a,b)=>a-b);}
function draw(){const canvas=el('graph');canvas.replaceChildren();const caption=group.n===0?'No two pentagons meet at an opening site.':highlight===null?'Select a numbered pentagon to highlight its contacts.':'Pentagon '+highlight+' touches '+neighbors(highlight).join(', ')+'.';el('caption').textContent=caption;
 group.edges.forEach(([a,b])=>{const p=group.points[a],q=group.points[b];canvas.append(svg('line',{x1:p[0],y1:p[1],x2:q[0],y2:q[1],class:'edge'+([a,b].includes(highlight)?' on':'')}));});
 group.points.forEach(([x,y],i)=>{const v=svg('g',{class:'vertex'+(i===highlight?' on':''),role:'button',tabindex:'0','aria-label':'Pentagon '+i+', '+neighbors(i).length+' contacts','aria-pressed':i===highlight,transform:'translate('+x+','+y+')'});const c=svg('circle',{r:10}),t=svg('text',{'text-anchor':'middle',dy:4.5});t.textContent=i;v.append(c,t);const toggle=()=>{highlight=highlight===i?null:i;draw();canvas.querySelectorAll('.vertex')[i].focus();};v.onclick=toggle;v.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();toggle();}};canvas.append(v);});}
function selectCore(c){selected=c;el('fullhash').textContent=c[0];el('support').textContent=c[4]===null?fmt(c[2])+' pass B types in this family.':'Q27 intrinsic opening rule: '+data.supports[c[4]]+'.';el('rows').querySelectorAll('tr').forEach(r=>r.classList.toggle('chosen',r.dataset.uid===c[0]));stateLink();}
function renderPanel(){el('gid').textContent=group.id;el('title').textContent=group.title;el('stats').replaceChildren(stat(group.types,'pass B types'),stat(group.q27,'carrying Q27'),stat(coresFor(group).length,'cores in view'),stat(group.n,'pentagons'),stat(group.edges.length,'opening sites'),stat(group.automorphisms,'graph group order'));draw();el('adjacency').textContent=group.points.map((_,v)=>v+' → '+neighbors(v).join(', ')).join('\n');
 el('rows').replaceChildren();el('embedding').textContent=group.n?'Embedding into the numbered icosahedron: '+group.embedding.map((w,i)=>i+' → '+w).join(', '):'The empty graph has an empty embedding.';
 el('coreOrder').textContent=subset()?'Sorted by Q27 types':'Sorted by pass B types';
 const q=search(),all=coresFor(group),byHash=q&&all.filter(c=>c[0].startsWith(q)),filtered=byHash&&byHash.length?byHash:all;
 if(!filtered.includes(selected))selected=filtered[0];page=Math.floor(filtered.indexOf(selected)/pageSize);
 const pages=Math.ceil(filtered.length/pageSize),first=page*pageSize,cores=filtered.slice(first,first+pageSize);
 el('pages').textContent=fmt(first+1)+'–'+fmt(first+cores.length)+' of '+fmt(filtered.length)+' cores';
 el('prev').disabled=page===0;el('next').disabled=page+1>=pages;
 const change=step=>{selected=filtered[(page+step)*pageSize];renderPanel();};el('prev').onclick=()=>change(-1);el('next').onclick=()=>change(1);
 cores.forEach(c=>{const r=document.createElement('tr');r.dataset.uid=c[0];const cell=r.insertCell(),b=document.createElement('button');b.type='button';b.className='corebtn';b.textContent=c[0].slice(0,10)+'…';b.title=c[0];b.setAttribute('aria-label','Select core '+c[0]);b.onclick=()=>selectCore(c);cell.append(b);[c[1],c[3],c[2],c[5]].forEach(k=>{const t=r.insertCell();t.className='num';t.textContent=fmt(k);});el('rows').append(r);});selectCore(selected);}
el('search').oninput=renderList;el('sort').onchange=renderList;el('scope').onchange=renderList;el('components').onchange=renderList;window.addEventListener('hashchange',()=>{startState();renderList();});startState();renderList();
</script></body></html>'''


if __name__ == '__main__':
    result = dataset()
    dest = OUT/'catalogue.html'
    dest.write_text(PAGE.replace('@@DATA@@', json.dumps(result,separators=(',',':'))))
    print(f"{len(result['groups'])} graphs, {result['cores']:,} cores, {result['total']:,} pass B types")
