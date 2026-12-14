"""Build the reconciled 13-family tables after running the individual audits."""
import json, csv, gzip, re, subprocess, itertools, zipfile, hashlib
from pathlib import Path
from collections import Counter, defaultdict
base=Path(__file__).resolve().parents[1]
out=base/'output'
tmp=base/'tmp'
src=base/'research'
reg=out/'parquet-atlas-remainder'
app=out/'dodecahedral-explorer'/'dist'
folder=out/'parquet-atlas-tables'
folder.mkdir(exist_ok=True)
def load(f):
    with (gzip.open if f.suffix=='.gz' else open)(f,'rt') as z:return json.load(z)
def data(name):return load(tmp/f'final-{name}.json')
def save(name,fields,rows):
    with (folder/f'{name}.csv').open('w',newline='') as z:
        w=csv.writer(z)
        w.writerow(fields)
        for row in rows:
            assert len(row)==len(fields)
            w.writerow(row)
def table(f):return list(csv.DictReader(f.open()))
P=data('pass')
L=data('large')
S=data('small')
F=data('families')
tree=load(out/'parquet-construction-tree.json')['tree']
G={int(r['shape']):r for r in table(reg/'contact-shapes.csv')}
owners={k:i for i,a,b in [(6,1,2),(7,3,3),(8,4,7),(9,23,23),(10,8,13),(11,14,17),(13,18,22)] for k in range(a,b+1)}
assert P['replayed_registers'] and S['missing']==S['extra']==S['duplicates']==0
names=P['families']
names[1]='Paired pentagonal rotundas'
names[5]='Pentagonal wheel and its extension'
names[7]='One diamond and its extensions'
names[10]='Triangles and their extensions'
tot=P['row_totals']
passes=P['passes']
rows=P['rows']
cols=P['totals']
grand=P['grand_total']
K=P['core_counts_excluding_dodecahedra_and_early']
KB=P['pass_B_core_counts_excluding_dodecahedra']
assert sum(x or 0 for x in K)==7322 and sum(x or 0 for x in KB)==6373
assert [sum(r) for r in rows]==tot and [sum(r) for r in zip(*rows)]==cols
assert sum(cols)==grand==sum(tot)==53319718==tree['types']
assert L['total']==sum(tot[:5])==53263576 and L['roundTrips']==L['total']-1
assert S['distinct']==sum(tot[5:])==56142
sm=['wheels','diamonds','one','no-contacts','paths','triangles','prisms','cycles']
for i,k in enumerate(sm,5):
    assert S['families'][k]['types']==tot[i]
    assert rows[i]==[S['families'][k]['passes'].get(s,0) for s in passes]
def count(lst,**kw):return sum(x['types'] for x in lst if all(x[k]==v for k,v in kw.items()))
def size(lst,**kw):return sum(all(x[k]==v for k,v in kw.items()) for x in lst)
joins=['seam','rectangles0','rectangles1','trapezoids1','antiprism']
jn=['Partial seam','Aligned rectangles','Staggered rectangles','Alternating trapezoids','Decagonal antiprism']
d=F['dodeca']
j=F['joins']
mid=F['midpoint']
br=F['br']
bi=F['bi']
assert [q['types'] for q in L['families']]==tot[:5]
assert sum(x['placements'] for x in d)==218 and sum(x['cores'] for x in j)==779
assert sum(x['full'] for x in j)==9695217
assert [count(d,m=m) for m in range(4)]==[22964388,834+42,30,10]
assert sum(x['words'] for x in F['cycles'])==78
assert [count(F['empty'],g=g) for g in range(7)]==[693,694,36,391,63,6,374]
assert [x['seed'] for x in F['prisms']]==passes[:16]
def dg(m):return [count(d,m=m,u=u) for u in range(4)]
def rot(one):return [sum(x['rows'][p] for x in j if x['kind']==one) for p in range(3)]
def bevel(t):return [count(br,b=t,p=p) for p in range(3)]
def cuts(t):return [count(bi,b=b,k=t) for b in range(1,7)]
leaves=[]
def leaf(n,branch,param,val):
    if val:leaves.append([n,names[n-1],branch,param,val])
for m in range(4):
    for u,n in enumerate(dg(m)):leaf(1,f'Modified centers = {m}',f'Seats = {u}',n)
leaf(1,'Bare dodecahedron','No truncation',1)
for x in j:
    for p,n in enumerate(x['rows']):
        leaf(2,jn[joins.index(x['kind'])],(f"Word {x['word']}, " if x['word'] else '')+f'restored poles = {p}',n)
for k in range(13):
    for r in ['free','balance','cycles']:leaf(3,f'Cut vertices = {k}',r,count(mid,k=k,rule=r))
for t in range(1,4):
    for p,n in enumerate(bevel(t)):leaf(4,f'Bevels = {t}',f'Restored poles = {p}',n)
for k in range(11):
    for t,n in enumerate(cuts(k),1):leaf(5,f'Bevels = {t}',f'Cut vertices = {k}',n)
for k,r in G.items():
    n=owners[k]
    if n in (6,8,10,11):
        assert count(F[sm[n-6]],shape=k)==int(r['types'])
        leaf(n,r['diagram'],f"Graph {k}",int(r['types']))
for x in F['diamonds']:leaf(7,'Belt' if x['word']=='R' else 'Seam','Eight rectangles' if x['word']=='R' else 'Word '+x['word'],x['types'])
for x in F['empty']:leaf(9,x['branch'],x['part'],x['types'])
for x in F['prisms']:
    for kind,v in zip(['Bare right prism','Wall attachments','Slabs'],x['rows']):leaf(12,x['seed'],kind,v)
for x in F['cycles']:leaf(13,G[x['shape']]['diagram'],f"Template {x['n']}",x['types'])
leaves.sort(key=lambda r:r[0])
assert [sum(x[-1] for x in leaves if x[0]==n) for n in range(1,14)]==tot
save('subdivisions',['number','family','construction','parameter','types'],leaves)
save('pass-matrix',['number','family',*passes,'types'],[[k+1,n,*r,v] for k,(n,r,v) in enumerate(zip(names,rows,tot))]+[['','Total',*cols,grand]])
save('pass-words',['order','pass','cyclic_word','types'],[[i,f,' '.join(map(str,w)),v] for i,(f,w,v) in enumerate(zip(passes,P['angle_words'],cols),1)])
save('families',['number','family','cores_in_B','other_cores','early','B','later','types'],
 [[k+1,n,KB[k],K[k]-KB[k] if K[k] else None,sum(r[:16]),r[16],sum(r[17:]),tot[k]] for k,(n,r) in enumerate(zip(names,rows))])
# Original pass counts by core, with dodecahedra and early maps treated separately.
fibers=load(out/'parquet-pass-b-union/ordinary-core-union.json')['fibers']
late=load(out/'parquet-construction-roots.json.gz')['types']
cc=defaultdict(Counter)
for uid,f in fibers.items():cc[uid]['B']=f['types']
for x in late.values():cc[x['core']][x['sector']]+=1
xref=[]
def addcore(n,uid,v,tag):
    assert sum(cc[uid].values())==v,(n,uid,v,cc[uid])
    xref.append([n,names[n-1],uid,tag,*[cc[uid][s] for s in passes[16:]],v])
for x in data('bridge')['cores']:
    addcore(x['family'],x['id'],x['count'],'Core index '+str(x['index']+1))
for n,ch in [(4,br),(5,bi)]:
    for x in ch:addcore(n,x['uid'],x['types'],'First type '+str(x['first']))
for x in table(reg/'ordinary-cores.csv'):
    addcore(owners[int(x['shape'])],x['core'],int(x['types']),x['diagram'])
ids={r[2] for r in xref}
assert len(ids)==len(xref)==7322 and ids.issubset(cc) and len(set(cc)-ids)==6
assert all(cc[u]=={'C5':1} for u in set(cc)-ids)
assert sum(r[-1] for r in xref)==30354258
for n in range(1,14):
    sub=[r for r in xref if r[0]==n]
    assert len(sub)==(K[n-1] or 0)
    if sub:assert [sum(r[k] for r in sub) for k in range(4,16)]==rows[n-1][16:]
xref.sort(key=lambda r:r[0])
save('ordinary-cores',['number','family','core_id','reference',*passes[16:],'types'],xref)
old=[x['types'] for x in tree['children']]
assert old==tot[:3]+[2510890,155,983]
def b_origin(n):return sum(r[-1] for r in xref if r[0]==n and r[4])
assert [b_origin(n) for n in [2,3,4,5]]==[17463561,10378819,1361433,1094436]
assert sum(r[-1] for r in xref if r[4])==30335900+17370
assert sum(r[-1] for r in xref if not r[4])==988
assert sum(b_origin(n) for n in [6,7,8,9,10,11,13])==55021
print('Checked',len(leaves),'disjoint table entries and',len(xref),'cores')
# All maps in passes after B. The dodecahedral bridge compares two explicit sets.
post=data('bridge-later')
bevel_result=data('bevel-bridge')
do=data('dodeca-bridge')
for n in range(1,6):
    if n==1:result=sum([Counter(x) for x in do['counts'].values()],Counter())
    else:result=(post if n<4 else bevel_result)['summary'][str(n)]
    assert [result.get(s,0) for s in passes[16:]]==rows[n-1][16:]
by_core={r[2]:r[0] for r in xref}
later={k:by_core.get(r['core'],1) for k,r in late.items()}
assert {uid:i for uid,i in later.items() if i in (2,3)}=={u:x['family'] for u,x in post['later'].items()}
assert {uid:i for uid,i in later.items() if i in (4,5)}=={x['id']:r['family'] for r in bevel_result['cores'] for x in r['samples'] if not x['isB']}
with gzip.open(out/'parquet-pass-10-maps.jsonl.gz','rt') as f:
    next(f)
    for z in f:
        u=json.loads(z)['key']
        if u not in later:later[u]=1
assert len(later)==66948 and Counter(later.values())==Counter({n:sum(r[17:]) for n,r in enumerate(rows,1)})
def checksum(ids):return hashlib.sha256(''.join(k+'\n' for k in sorted(ids)).encode()).hexdigest()
assert checksum([u for u,i in later.items() if i==1])==do['later_sorted_id_lines_sha256']
assert len(leaves)==232
print('All',len(later),'later IDs reconciled')
save('later-map-ids',['number','pass','map_id','ordinary_core_if_applicable'],
    [[i,late[u]['sector'] if u in late else 'C10',u,late[u]['core'] if i!=1 else ''] for u,i in sorted(later.items(),key=lambda z:(z[1],z[0]))])
save('graph-shapes',['number','shape','graph','templates','cores','types'],[[owners[k],k,r['diagram'],r['templates'],r['cores'],r['types']] for k,r in G.items()])
# Typeset a compact, eight-page ledger in AMS-LaTeX.
doc=[]
def w(s):doc.append(s)
def fmt(v):return f'{v:,}' if isinstance(v,int) else str(v)
def z(v):return fmt(v) if v else r'\textcolor{slate}{--}'
def ac(v):return r'\ac{'+fmt(v)+'}'
def sub(s,n=''):w(r'\sub{'+s+(r'\hfill '+fmt(n) if n else '')+'}')
def note(s):w(r'\note{'+s+'}')
def ban(n,rub,title):
    if n>1:w(r'\newpage')
    w(r'\banner{'+str(n)+'}{'+rub+'}{'+title+'}')
def line(row):return ' & '.join(map(fmt,row))+r'\\'
def chart(head,body,align,total=None,scale=1.16,font='small',sep=3):
    assert len(head)==len(align)
    w('{\\'+font+r'\renewcommand{\arraystretch}{'+str(scale)+r'}\setlength{\tabcolsep}{'+str(sep)+r'pt}\par\noindent\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+align+r'@{}}\toprule')
    w(line([r'\hd{'+x+'}' for x in head])+r'\midrule')
    for r in body:
        if r is None:w(r'\midrule')
        else:
            assert len(r)==len(head),(head,r)
            w(line(r))
    if total:
        assert len(total)==len(head)
        w(r'\midrule'+line([ac(x) if x!='' else '' for x in total]))
    w(r'\bottomrule\end{tabular*}\par}')
def matrix(keys,values):
    return [[q,*map(z,v),ac(sum(v))] for q,v in zip(keys,values)]
def totals(v):return ['Total',*map(sum,zip(*v)),sum(map(sum,v))]
def code(s):return r'\texttt{'+s+'}'
header=(src/'parquet_atlas_remainder.tex').read_text()
w(r"""\documentclass[11pt,a4paper]{amsart}
\usepackage[T1]{fontenc}
\usepackage{amssymb,lmodern,booktabs,tabularx,tikz,microtype}
\usepackage[left=16.5mm,right=16.5mm,top=15mm,bottom=15mm]{geometry}
\usepackage[hidelinks,pdftitle={Parquet Atlas | Classification of 53,319,718 types}]{hyperref}
\definecolor{ink}{HTML}{142E43}
\definecolor{sea}{HTML}{006960}
\definecolor{slate}{HTML}{425D70}
\definecolor{gold}{HTML}{AC4F20}
\definecolor{faint}{HTML}{CDDFE4}
\color{ink}\pagestyle{empty}\raggedbottom
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}
\newcommand{\banner}[3]{\hypertarget{p#1}{}{\small\sffamily\bfseries\color{sea}\hyperlink{p1}{PARQUET ATLAS}\quad / \quad #2\hfill #1 OF 8\par}
{\sffamily\bfseries\fontsize{22}{25}\selectfont #3\par}{\color{faint}\hrule height .9pt}\smallskip}
\newcommand{\sub}[1]{\par\medskip{\sffamily\bfseries\large\color{sea}#1\par}\nobreak}
\newcommand{\ac}[1]{{\bfseries\color{sea}#1}}
\newcommand{\hd}[1]{{\sffamily\bfseries\color{slate}#1}}
\newcommand{\note}[1]{\par{\small\color{slate}#1\par}}
\newcommand{\sketch}[1]{\begin{tikzpicture}[x=.90mm,y=.90mm,baseline=-.9mm]
\path[use as bounding box](-12,-4.15)rectangle(12,4.15);#1\end{tikzpicture}}
\begin{document}\thispagestyle{empty}""")

ban(1,'CLASSIFICATION','The 53,319,718 types in the Parquet Atlas')
w(r"""The thirteen construction families account for every type in the recorded census. The early, B and later columns group the original 28 first-face passes. Each row adds across to its Atlas total, and each column can be checked against the census.""")
pg=[2,2,3,3,3,4,5,4,5,4,4,6,6]
def link(n,s):return r'\hyperlink{p'+str(n)+'}{'+s+'}'
overview=[]
for n,(r,t,name) in enumerate(zip(rows,tot,names),1):
    if n in [4,6,12]:overview.append(None)
    overview.append([n,link(pg[n-1],name),z(sum(r[:16])),z(r[16]),z(sum(r[17:])),ac(t)])
chart(['No.','Construction family','Early','Pass B','Later','All types'],overview,'rlrrrr',['','Total',sum(cols[:16]),cols[16],sum(cols[17:]),grand],1.42,sep=2)
note(r'Click a family name to see its subdivisions. A dash in a count column means zero. The page heading returns to this table.')
sub('What counts as one type')
w(r"""A type records the incidence map of the maximal faces and the angle at each face corner. Vertex names and construction marks are forgotten. A map and its mirror count once. Varying the lengths while preserving the angle-labelled map leaves the type unchanged.""")
note(r'The finite census excludes four standard infinite families. These are the regular-faced prisms and antiprisms and the end and middle pieces obtained from antiprisms by cuts parallel to the bases.')
sub('How the families fit together')
w(r"""\ac{50,807,690} types come from the first three families. The two beveled constructions add \ac{2,455,886}. The completed contact graphs account for \ac{55,987}, and the sixteen early passes supply \ac{155} prisms and slabs.""")
w(r"""\ac{232 subdivisions} in the accompanying table add to the same total. The detailed tables below also show alternative groupings of the same types. For example, a join and its seam word describe two levels of one classification.""")
sub('Verification guide')
w(link(7,r'\ac{Page 7}\quad All 28 original passes and the earlier six construction branches.')+r'\par')
w(link(8,r'\ac{Page 8}\quad Core identities, symmetry counts, individual map checks and limits of the audit.'))
ban(2,'FAMILIES 1 AND 2','Seats, modified centers and rotunda joins')
sub('1. Decorated dodecahedra',tot[0])
w('Each cell includes all allowed choices of collapsed panels, cupola states and beveled edges, up to the 120 symmetries of the dodecahedron.')
v=[dg(m) for m in range(4)]
chart(['Centers','0 seats','1 seat','2 seats','3 seats','Types'],matrix(range(4),v)+[None,['Decorated',*map(sum,zip(*v)),22965304],['Bare','','','','',1]],'lrrrrr',['Total','','','','',tot[0]],1.16)
note(r'The 876 one-center types include 834 in the old one-center branch and 42 antipodal cupola variants. The latter are in the 48-type cell with one seat. The bare dodecahedron is separate.')
sub('2. Paired pentagonal rotundas',tot[1])
v=[rot(q) for q in joins]
chart(['Join','0 poles','1 pole','2 poles','Types'],matrix(jn,v),'lrrrr',totals(v))
note('The columns count restored polar tips. A separate split takes lateral tips into account. There are 9,695,217 types with both rotundas intact and 7,768,344 with at least one restored tip.')
sub('The 22 seam words within the first join',17361010)
note(r'At each of five positions, \texttt{0} retains a shared edge. A \texttt{+} or \texttt{-} inserts a trapezoid with its short base on the upper or lower cap, respectively. Each word includes all tip restorations and openings.')
def seamrow(x):return [code(x['word']),x['cores'],x['types']]
chart(['Word','Cores','Types']*2,[seamrow(x)+seamrow(y) for x,y in zip(j[:11],j[11:22])],'lrrlrr',scale=1.12)
note('The seam words give 767 ordinary cores. The four other joins contribute three cores each, bringing the total to 779.')
ban(3,'FAMILIES 3 TO 5','Icosahedral cuts and the two bevel families')
sub('3. Midpoint cuts of the icosahedron',tot[2])
note(r'A cut replaces one original vertex by a pentagon through the five edge midpoints. Each of the 82 inequivalent cut sets has one of three rules for opening contacts. The columns count resulting types.')
rules=['free','balance','cycles']
v=[[count(mid,k=k,rule=r) for r in rules] for k in range(13)]
chart(['Cuts','Cut sets','Free','Balance','Cycles','Types'],[[k,size(mid,k=k),*map(z,row),ac(sum(row))] for k,row in enumerate(v)],'lrrrrr',['Total',82,*map(sum,zip(*v)),tot[2]],1.04)
note(r'In 64 free cut sets every subset is allowed. For 17 sets a valid choice meets both designated groups of contacts or neither. In the fully cut case each selected arc must lie on a directed cycle.')
sub('4. Beveled paired rotundas',tot[3])
v=[bevel(t) for t in range(1,4)]
chart(['Bevels','0 restored poles','1 restored pole','2 restored poles','Types'],matrix(range(1,4),v),'lrrrr',totals(v),1.10)
note('A bevel widens an edge between restored tips into a rectangle. No two bevels may share a tip. A restored pole still counts if a bevel uses it.')
sub('5. Beveled icosahedral cuts',tot[4])
v=[cuts(k) for k in range(11)]
chart(['Cuts','1 bevel','2 bevels','3 bevels','4 bevels','5 bevels','6 bevels','Types'],matrix(range(11),v),'lrrrrrrr',totals(v),1.04,sep=2)
note(r'Both counts are exact. With \(k\) cuts and \(b\) disjoint bevels we need \(k+2b\leq12\). There are \ac{2,578} types with six cuts and three bevels. The eight types with zero cuts are in the first row.')

ban(4,'FAMILIES 6 TO 11 AND 13','The 23 completed pentagon contact graphs')
note(r'Close ordinary openings, clip each fivefold tip surrounded by five \(60^\circ\) angles, then close newly formed ordinary openings. Draw a dot for each equiangular pentagon in a contact and join each contacting pair. Omit isolated pentagons. A diamond consists of two triangles sharing one edge.')
sk={int(l.split(' & ')[0]):l.split(' & ')[1] for l in header.splitlines() if re.match(r'^\d+ & \\sketch',l)}
sk[23]=r'\(\varnothing\)'
graph=[]
for k in [*range(1,8),23,*range(8,23)]:
    q=G[k]
    if k in (3,4,23,8,14,18):graph.append(None)
    desc={2:'Wheel with a triangle on a rim edge',13:'Separate edge and three-vertex path',21:'Triangular prism less a lateral edge'}.get(k,q['diagram'])
    graph.append([owners[k],sk[k],desc,int(q['templates']),int(q['cores']),ac(int(q['types']))])
chart(['Family','Graph','Shape','Templates','Cores','Types'],graph,'rclrrr',['','','Total',1024,4166,55987],1.0,sep=1.5)
note(r'A core retains the entire angle-labelled map after ordinary contraction. A template groups cores by also clipping tips of degree three and four and making the prescribed contractions until stable. Several templates may share a graph. Only the final column counts bodies.')
ban(5,'FAMILIES 7 AND 9','Diamond joins and bodies without contacts')
sub('7. Two disjoint diamonds',tot[6])
w(r'The same contact graph supports eleven templates. Read the three positions from left to right. A zero retains a common edge. The two signs indicate which side takes the short base of a trapezoid. The last template joins the rims with eight rectangles.')
dia=F['diamonds']
def addr(x):
    a=x['first']
    return f"{a:,}--{a+x['types']-1:,}" if x['types']>1 else fmt(a)
chart(['Template','Join','Cores','Type numbers','Types'],[[x['n'],code(x['word']) if x['word']!='R' else 'Rectangle belt',len(x['cores']),addr(x),x['types']] for x in dia],'llrrr',['Total','',156,'',13384],1.12)
sub('9. No pentagon contacts after completion',tot[8])
w('There can still be isolated equiangular pentagons. Each of the 2,257 cores gives one type. The Atlas assigns each to the first applicable construction branch.')
empty=F['empty']
short=['Diagonal cuts','Reflected frames','Equatorial planes','Octagonal','Decagonal','Other large faces','Other small faces']
part=['Box with diagonal cuts','Two reflected cubic frames','Reflected frames with equatorial planes','Decorated cube, optionally with a square cupola','Cut square cupola','Other octagonal belts','Cut pentagonal cupola','Flat decagonal base','Decagonal belts','Large collars and roofs','Other removable caps or collars','Roofed prisms on a mixed pentagon','Cut triangular cupola','Other cases with an equiangular pentagon','Other cases without an equiangular pentagon']
er=[]
for g in range(7):
    if g>2:er.append(None)
    for k,x in enumerate(x for x in empty if x['g']==g):
        er.append(['' if k else short[g],part[x['s']],x['types'],'' if k else ac(count(empty,g=g))])
chart(['Branch','Construction or feature','Types','Branch total'],er,'llrr',['Total','','',2257],1.18,sep=2)
note('Read either numerical column separately. The five cut triangular cupolas split into one case in the 12-gon pass and four in the hexagon pass. These seven branches share 650 distinct templates in total.')
ban(6,'FAMILIES 12 AND 13','Prisms, slabs and the last 53 types')
sub('12. Prisms and slabs in the sixteen early passes',155)
w(r'Each face word lists cyclic angle labels, read in either direction. A label \(k\) denotes \(180^\circ-360^\circ/k\). Exponents indicate repetition. The first eligible word in census order determines the pass.')
def word(w):
    def power(a,g):
        n=len(list(g))
        return str(a)+('^{'+str(n)+'}' if n>1 else '')
    return r'\((' + ','.join(power(a,g) for a,g in itertools.groupby(w))+r')\)'
early=['F','30-heptagon','O','H',r'\(H_p\)','Mixed 11-gon','Mixed octagon','Symmetric decagon','Unequal decagon','Mixed nonagon','Right octagon','P','K','G','S','W']
chart(['Pass','First face word','Bare','On walls','Slabs','Types'],[[early[k],word(P['angle_words'][k]),*map(z,x['rows']),ac(sum(x['rows']))] for k,x in enumerate(F['prisms'])],'llrrrr',['Total','',16,106,33,155],1.11)
note('Each pass has a bare right prism. Wall attachments give 106 more types and triangular or trapezoidal slabs give 33.')
sub('13. Cycles, prisms and antiprisms',53)
w('These names describe the completed graph. The marked rectangles of a template can survive, contract to points or leave ridges. Symmetries of each template identify equivalent choices.')
cy=F['cycles']
chart(['Template','Completed graph','Labelled words','Type numbers','Types'],[[x['n'],G[x['shape']]['diagram'].replace('minus one lateral edge','less a lateral edge'),x['words'],addr(x),ac(x['types'])] for x in cy],'llrrr',['Total','',78,'',53],1.10,sep=2)
note('The first eight templates give 37 four-cycle types. The other four add 16. These 53 types have contacts after completion, which separates them from family 9.')

ban(7,'CENSUS CROSS-CHECK','From the 28 face passes to 13 families')
w(r'The first sixteen passes are disjoint and belong entirely to family 12, as detailed on page 6. The remaining twelve columns appear below. The pass \(B\) uses the mixed pentagon \((3,6,6,6,6)\). The label \(C_n\) denotes the equiangular \(n\)-gon, \(Z=(3,3,6,6)\) and \(A=(3,6,3,6)\).')
shortnames=['Dodecahedra','Paired rotundas','Midpoint cuts','Beveled rotundas','Beveled cuts','Wheels','Two diamonds','One diamond','No contacts','Paths','Triangles','Prisms and slabs','Cycles and prisms']
def pn(p):return r'\(C_{'+p[1:]+'}\)' if p[0]=='C' else p
def cross(lo,hi):
    chart(['No.','Family',*map(pn,passes[lo:hi])],[[k+1,shortnames[k],*map(z,v[lo:hi])] for k,v in enumerate(rows)],'rlrrrrrr',['','Total',*cols[lo:hi]],1.06)
cross(16,22)
cross(22,28)
note(r'For example, the 11,245 hexagon-pass maps occupy nine families. The five largest families contribute 10,747 of them. Each column agrees with its original register and each row, including the early passes, agrees with page 1.')
sub('Where the old six branches went')
w('The first three families and the 155 early cases retain their original counts. The former 5,517 other pass-B cores and the 983 residual cases split as follows.')
chart(['Destination','From 5,517 cores','From 983','All types'],[['4. Beveled paired rotundas',1361433,z(0),1361433],['5. Beveled icosahedral cuts',1094436,17,1094453],['6--11 and 13. Completed graphs',55021,966,55987]],'lrrr',['Total',2510890,983,2511873],1.14)
note('A core present in pass B can have descendants first counted later. For example, 1,094,436 beveled cuts come from pass-B cores, including 325 later descendants. Only 1,094,111 beveled cuts belong to pass B itself.')
ban(8,'VERIFICATION','How the coverage was checked')
w(r'The 13 row totals and 28 column totals agree with their respective registers. An omission and a duplicate could cancel in a total, so the audit also checks identities and individual parameter choices.')
sub('1. One family per ordinary core')
w('After assigning the early passes and the dodecahedral constructions, 30,354,258 types remain. Closing all ordinary openings assigns each to one of 7,322 distinct angle-labelled cores. Each core occurs in one family only. The count of descendants was checked for each core.')
bands=[[1],[2],[3],[4],[5,6,7,8,9,10,12]]
crows=[]
for lab,group in zip(['Paired rotundas','Midpoint cuts','Beveled rotundas','Beveled cuts','Completed graphs'],bands):
    a=sum(KB[k] for k in group)
    crows.append([lab,z(a),z(sum(K[k] for k in group)-a),sum(K[k] for k in group),sum(tot[k] for k in group)])
chart(['Origin','Cores in B','Other cores','All cores','Types'],crows,'lrrrr',['Total',6373,949,7322,30354258],1.14)
note('The 6,373 cores in B account for 30,335,900 pass-B types and 17,370 later maps. The other 949 cores carry 988 types. The remaining 22,965,460 types are exactly the dodecahedral and early families.')
sub('2. Exhaustive parameter checks for families 1 to 5')
w(r'The index check decoded every choice and recovered its rank. Within each block it also checked the number of selected edges and strict ordering. The bare dodecahedron has its own entry.')
chart(['Family','Placements or cores','Blocks','Rank checks','Types'],[[shortnames[k],x['placements'],x['blocks'],x['roundTrips'],x['types']] for k,x in enumerate(L['families'])],'lrrrr',['Total','',26998,53263575,53263576],1.1)
note('Independent Burnside counts reproduced all eight populated center/seat cells, all five join totals and all thirteen cut counts. Enumerating opening masks for the two beveled families reproduced both totals after testing admissibility and identifying symmetries.')
sub('3. Comparing individual angle-labelled maps')
w(r'All \ac{66,948} maps from the passes after B were rebuilt and matched individually. The final eight families were also regenerated from templates and prism or slab recipes. Their \ac{56,142} canonical identifiers agreed exactly, with zero missing, extra or repeated maps. These checks overlap in 2,265 later maps.')
w(r'Together they cover all 155 early maps, all 66,948 later maps and 53,722 pass-B maps, or \ac{120,825} distinct types. In families 1 to 5, the presence of a B face was tested for every parameter choice. Direct map checks in pass B include the first and last choices on each core in families 2 to 5 and 2,547 dodecahedral samples.')
note('This establishes coverage relative to the recorded census. It relies on the underlying geometric classification and its admissibility criteria. It does not independently enumerate all convex surfaces or validate every 3D realization.')
w(r'\end{document}')
tex=src/'parquet-atlas-classification.tex'
tex.write_text('\n'.join(doc)+'\n')
subprocess.run(['tectonic','--keep-logs','-o',str(tmp),str(tex)],cwd=base,check=True)
(out/'parquet-atlas-classification.pdf').write_bytes((tmp/'parquet-atlas-classification.pdf').read_bytes())

