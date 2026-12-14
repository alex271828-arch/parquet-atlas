"""Render the six linked graph sheets with ReportLab on the project Mac."""
from math import sin, cos, pi, sqrt
from pathlib import Path
import csv, json
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A3, landscape
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as rgb
O=Path(__file__).resolve().parents[2]/'output/b-universal'
dest=O.parent/'pdf/pass-b-proof-graph.pdf'
def read(name):return json.loads((O/name).read_text())
def rows(name):
    with (O/'complete'/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))
r=read('complete/result.json')
chk=read('complete/comparison.json')
assert all(chk[k] for k in ['exact_core_set','exact_base_set','each_multiplicity_equal'])
c,s,g=[read('seven/'+i+'.json')for i in ['coverage','result','generate']]
ten,eight,caps=read('ten/summary.json'),read('eight/result.json'),read('c20.json')['totals']
cases,fibres,bases=[rows(i+'.tsv') for i in ('cases-101','fibres','bases')]
assert tuple(map(len,(bases,fibres,cases)))==(898,6373,101)
assert sum(int(row['types'])for row in bases)==r['pass_B']==53252615
assert sum(int(row['openings'])for row in fibres)==r['ordinary']['types']==30335900
assert sum(int(row['types'])for row in cases)==589+16*2+8*4+4*32==781
assert (c['nodes'],c['closed'],s['inputs'],s['outcomes']['strict'])==(274465726,27146,7476,5544)
assert s['contributing']['total']==593 and s['replay']
assert s['screening']==dict(flat=4211,screened=644,**{'interval exclusion':2559,'no possible B':62})
assert g['raw_choices']==22203 and g['survivors']['total']==5544
assert (eight['anchored'],eight['layers'],eight['rim'],eight['with_B'])==(44,964,465,282)
assert (ten['direct'],ten['paired'],ten['unpaired'],ten['kept'])==(247,173,195,544)
assert (caps['starts'],caps['caps'],caps['unmarked_B'])==(26,152,120)
for k,v in zip(['five positive','five nonmetric','seven positive','seven nonmetric','C8','C10','C12','C20'],
  [(154,2155,27885317),(69,902,1137852),(253,1532,955638),(117,955,339841),(11,282,282),(119,544,16850),(1,1,1),(1,2,119)]):
    assert tuple(r['branches'][k][i] for i in ('bases','cores','types'))==v
assert r['decorated']==dict(bases=173,T22_only=17124416,Q25_only=67851,both=5724448,types=22916715)
assert sum(int(x['cores']) for x in cases)==617
for k,v in [('ser','Georgia'),('it','Georgia Italic'),('num','Georgia Bold'),('reg','Arial'),('bd','Arial Bold')]:
    fm.registerFont(TTFont(k,'/System/Library/Fonts/Supplemental/'+v+'.ttf'))
W,H=1200,850
pw,ph=landscape(A3)
doc=canvas.Canvas(str(dest),pagesize=(pw,ph),pageCompression=1)
doc.setTitle('Pass B | A graph of the completeness proof')
doc.setAuthor('Parquet polyhedra project')
ink='#152F43'; muted='#425C6C'; soft='#D7E2E6'; paper='#FCFCFA'; white='#FFFFFF'
sea='#02675F'; gold='#925018'; plum='#6E477B'; wire='#557383'; royal='#285983'
light={ink:'#EAF0F3',sea:'#E2F3EF',gold:'#FBEDDB',plum:'#F2EBF5',royal:'#E6F0FA',muted:'#EEF2F3'}
log=[]
def rect(x,y,w,h,col,rad=0,border=None,th=.9):
    doc.setFillColor(rgb(col));doc.setLineWidth(th)
    if border:doc.setStrokeColor(rgb(border))
    doc.roundRect(x,H-y-h,w,h,rad,fill=1,stroke=bool(border))
def dot(x,y,rad,col):
    doc.setFillColor(rgb(col));doc.circle(x,H-y,rad,fill=1,stroke=0)
def text(x,y,txt,font='reg',size=14,col=ink,align='center',maxw=None):
    txt=str(txt)
    w=fm.stringWidth(txt,font,size)
    if maxw and w>maxw+.1:log.append((pg,'width',txt,round(w-maxw,1)))
    if any(ord(ch) not in fm.getFont(font).face.charToGlyph for ch in txt):
        log.append((pg,'glyph',font,[ch for ch in txt if ord(ch) not in fm.getFont(font).face.charToGlyph]))
    doc.setFillColor(rgb(col));doc.setFont(font,size)
    start=x-{'left':0,'right':w,'center':w/2}[align]
    assert start>0 and start+w<W and 0<y<H,(x,y,txt)
    doc.drawString(start,H-y,txt)
def line(points,col=wire,th=1.35,dash=False):
    doc.saveState();doc.setStrokeColor(rgb(col));doc.setLineWidth(th)
    if dash:doc.setDash(4,3)
    doc.setLineJoin(1);doc.setLineCap(1)
    p=doc.beginPath();p.moveTo(points[0][0],H-points[0][1])
    for x,y in points[1:]:p.lineTo(x,H-y)
    doc.drawPath(p,fill=0,stroke=1);doc.restoreState()
def arrow(points,col=wire,dash=False):
    line(points,col,1.5,dash)
    x,y=points[-1];a,b=points[-2];d=((x-a)**2+(y-b)**2)**.5
    u,v=(x-a)/d,(y-b)/d
    line([(x-6*u+3.5*v,y-6*v-3.5*u),(x,y),(x-6*u-3.5*v,y-6*v+3.5*u)],col,1.5)
def down(x,a,b,col=wire,dash=False):arrow([(x,a+1),(x,b-3)],col,dash)
def right(a,b,y,col=wire):
    sign=1 if b>a else -1
    arrow([(a+2*sign,y),(b-4*sign,y)],col)
def branch(src,top,targets,bottom,via=None,col=wire,dash=False):
    src=[src] if isinstance(src,(int,float)) else src
    targets=[targets] if isinstance(targets,(int,float)) else targets
    y=via or (top+bottom)/2
    for x in src:line([(x,top+1),(x,y)],col,1.45,dash)
    bounds=src+targets
    line([(min(bounds),y),(max(bounds),y)],col,1.45,dash)
    for x in targets:arrow([(x,y),(x,bottom-3)],col,dash)
    if len(src)>1:
        for x in targets:dot(x,y,2.25,col)
def polygon(v,fill,stroke=ink,lw=1.45):
    p=doc.beginPath();p.moveTo(v[0][0],H-v[0][1])
    for x,y in v[1:]:p.lineTo(x,H-y)
    p.close();doc.setStrokeColor(rgb(stroke));doc.setFillColor(rgb(fill));doc.setLineWidth(lw)
    doc.drawPath(p,fill=1,stroke=1)
def reg(x,y,n,rad,shift=0):
    return [(x+rad*sin(2*pi*(i+shift)/n),y-rad*cos(2*pi*(i+shift)/n))for i in range(n)]
def markB(x,y):
    v=[(x+u,y+w)for u,w in [(0,-26),(22,-26+22*sqrt(3)),(15,-26+29*sqrt(3)),(-15,-26+29*sqrt(3)),(-22,-26+22*sqrt(3))]]
    polygon(v,light[sea],sea,1.8)
    for j,a in enumerate(v):dot(*a,2.9 if j==0 else 1.9,gold if j==0 else sea)
    text(x,y+13,'B','it',19,sea)
def link(x,y,w,h,to):
    doc.linkRect('',str(to),(x,H-y-h,x+w,H-y),relative=1,thickness=0)
def node(x,y,w,h,head,sub=(),col=ink,mode='wash',fs=16,bs=13.4,to=None,ser=False):
    if isinstance(sub,str):sub=[sub]
    if mode=='dark':fill,stroke,t,z=col,None,white,white
    elif mode=='paper':fill,stroke,t,z=white,'#C5D5DB',col,ink
    else:fill,stroke,t,z=light[col],None,col,ink
    rect(x-w/2,y,w,h,fill,6,stroke)
    lh=bs*1.26
    offset=y+(h-fs-(len(sub)*lh+3 if sub else 0))/2+fs*.83
    text(x,offset,head,'num' if ser else 'bd',fs,t,maxw=w-16)
    for i,txt in enumerate(sub):text(x,offset+4+(i+1)*lh,txt,'reg',bs,z,maxw=w-16)
    if to:link(x-w/2,y,w,h,to)
def label(x,y,s,col=muted,align='center',size=11.4):text(x,y,s,'bd',size,col,align)
titles=['Whole proof','Contraction & opening','Seven words','Octagons & large faces','Decagons','Independent checks']
def page(n,title,kicker,sub,ref):
    global pg
    pg=n
    if n>1:doc.showPage()
    doc.scale(pw/W,ph/H)
    doc.bookmarkPage(str(n));doc.addOutlineEntry(titles[n-1],str(n))
    rect(0,0,W,H,paper)
    markB(61,57);link(31,23,61,67,1)
    label(103,32,'PARQUET POLYHEDRA     /     PASS B     /     '+kicker,sea,'left',11)
    text(103,67,title,'ser',30,ink,'left',935)
    text(103,91,sub,'reg',14,muted,'left',1050)
    text(1162,42,'0%d   /   06'%n,'bd',14,ink,'right')
    text(1162,64,ref,'reg',12.2,muted,'right')
    line([(38,108),(1162,108)],soft,1);line([(38,794),(1162,794)],soft,1)
    for j,(x,w) in enumerate([(38,141),(182,210),(395,162),(560,217),(780,141),(924,238)],1):
        if j==n:rect(x,804,w,31,light[sea],5)
        text(x+w/2,824,'0%d   %s'%(j,titles[j-1]),'bd' if j==n else 'reg',12.7,sea if j==n else muted,maxw=w-8)
        link(x,800,w,40,j)
def source(s): text(38,782,s,'reg',11.7,muted,'left',1124)
def section(x,y,txt,width,col=royal):
    label(x,y,txt,col,'left')
    j=x+fm.stringWidth(txt,'bd',11.4)+12
    if j<x+width:line([(j,y-4),(x+width,y-4)],soft,1)
def tab(x,y,head,rows,widths,height=27,col=sea):
    for i,row in enumerate([head]+rows):
        z=y+i*height
        if i==0:rect(x,z,sum(widths),height,light[col],3)
        else:line([(x,z+height),(x+sum(widths),z+height)],soft,.8)
        pos=x
        for j,(entry,width) in enumerate(zip(row,widths,strict=True)):
            text(pos+(width-10 if j else 10),z+height*.5+4.4,entry,'bd' if not i or j==len(row)-1 else 'reg',12.8,
                 col if not i or j==len(row)-1 else ink,'right' if j else 'left',width-16)
            pos+=width

page(1,'How pass B gives 53,252,615 types','THE COMPLETENESS ARGUMENT',
     'Count convex parquet polyhedra with at least one B face and positive defect at every vertex. A type records the sphere map and its corner labels, up to reflection.','Theorem 1   /   §§1, 10')
node(210,129,344,85,'Residual face words',
     ['B = 36666,   A = 3636,   Z = 3366','Constant words of sizes 3, 4, 5, 6, 8, 10, 12, 16, 20'],ink,'paper',16,13)
right(382,421,171)
node(600,129,358,85,'Canonical reduction   /   02',
     ['Contract ordinary edges to obtain the core.','Three local operations determine its angular base.'],ink,'dark',17,13,2)
right(779,818,171)
node(990,129,344,85,'Exact recovery   /   02',
     ['Invert the operations and certify realizability.','Identify openings under all map symmetries.'],ink,'paper',16,13,2)
down(600,214,239)
node(600,239,566,51,'Split by the largest corner label',
     'Every label above six survives reduction. No inverse introduces one.',royal,'wash',15,13.1)
xs=[144,372,600,828,1056]
branch(600,290,[144,372,600,942],323)
for x,h,t,j in [(144,'At most 6','Seven face words   /   03',3),(372,'8','Octagonal collars   /   04',4),
                 (600,'12, 16 or 20','Cap geometry   /   04',4),(942,'10','Decagon adjacency in the reduced base   /   05',5)]:
    node(x,323,440 if j==5 else 212,59,h,t,royal,'wash',19,13,j,True)
for x in xs[:3]:down(x,382,415)
branch(942,382,[828,1056],415)
for i,(x,(k,txt,a,b,j)) in enumerate(zip(xs,[
 ('Grow vertex stars',['Exhaust both root ranges.','Test folds and lengths.','Count feasible openings.'],'30,318,648','593 bases   /   5,544 cores',3),
 ('Close the rim',['Handle all nine free folds.','Remove the open crown.','Realize by cube and cupola.'],'282','11 bases   /   282 cores',4),
 ('Fill smaller caps',['Try 26 bracelets.','The three sizes contribute','1, 0 and 119 types.'],'120','2 bases   /   3 cores',4),
 ('No adjacent pair',['Restore eligible crowns.','Check the strict links.','Count feasible openings.'],'16,850','119 bases   /   544 cores',5),
 ('An adjacent pair',['Bevel disjoint edges.','Require a surviving B.','Count symmetry orbits.'],'22,916,715','173 bases   /   decorations',5)])):
    col=gold if i==4 else sea
    node(x,415,212,90,k,txt,col,'paper',15.4,13.1,j)
    down(x,505,532,col)
    node(x,532,212,61,a,b,col,'wash',19.5,13,j,True)
branch(xs[:4],593,486,623,col=sea)
down(1056,593,623,gold)
node(486,623,620,59,'30,335,900 types outside the decorations',
     '725 angular bases   /   6,373 ordinary cores   /   one orbit per type',sea,'dark',18,13.5,2)
node(1011,623,302,59,'Decorated family','Every decorated type is its own core.',gold,'dark',17,13.2,5)
branch([486,1011],682,600,712)
node(600,712,540,53,'53,252,615 distinct types','898 angular bases in total',ink,'dark',19,13.3,ser=True)
arrow([(871,738),(927,738)],plum,True)
node(1046,712,232,53,'Independent checks   /   06','No input from either catalogue',plum,'wash',14,12.6,6)
label(38,725,'ANGLE LABELS',muted,'left')
text(38,744,'Label k denotes an angle of 180° − 360°/k.','reg',12.6,muted,'left',285)
source('Ordinary cores and openings in pass B   /   Select a branch or a numbered tab to follow its argument. Dashed arrows lead only to checks.')

page(2,'Why reduction and recovery are exhaustive','THE COMMON ARGUMENT',
     'A normal on the sphere represents a face. A spherical cell represents a vertex star. The drawings show the local incidences before and after reduction.','§§2, 3, 5')
section(38,132,'FORWARD   /   CANONICAL REDUCTION ON THE NORMAL FAN',1124)
for i,(x,h,a,b) in enumerate([(216,'I   •   Merge a pair of triangles','Two k66 ends agree on k. Erase their shared','side to leave a 3k3k cell. Use k = 5 first.'),
                              (600,'II   •   Remove a pentagonal wheel','A ring of 566 and alternating 3535 cells','forces a regular 33333 cell after removal.'),
                              (984,'III   •   Suppress a rectangular bevel','With equal banks of size k = 5, 8 or 10 and','66 ends, a rectangle leaves two 3kk ends.')]):
    text(x,161,h,'bd',16,ink)
    for side,cx in enumerate((x-76,x+76)):
        cy=217
        pts=reg(cx,cy,5,38) if i==1 else [(cx-49,cy),(cx,cy-34),(cx+49,cy),(cx,cy+34)]
        polygon(pts,light[royal if side==0 else sea],royal if side==0 else sea)
        if side==0 and i==0:line([pts[0],pts[2]],gold,2.3)
        if not side and i:
            for end in pts:line([(cx,cy),end],gold,1.85)
            dot(cx,cy,3.7,gold)
        if side and i==2:line([pts[0],pts[2]],sea,1.75)
        for point in pts:dot(*point,2.5,ink)
    right(x-21,x+21,217)
    text(x,278,a,'reg',13.45,ink,maxw=360);text(x,296,b,'reg',13.45,ink,maxw=360)
for x in [408,792]:line([(x,149),(x,302)],soft,1)
node(216,314,356,45,'The k = 5 mergers define the ordinary core.',(),royal,'wash',13.4)
right(394,422,337)
node(600,314,356,45,'Finish I with k = 3, 4. Apply II and III.',(),royal,'wash',13.4)
right(778,806,337)
node(984,314,356,45,'The angular base can lack positive lengths.',(),royal,'wash',13.4)
section(38,388,'REVERSE   /   EVERY ORIGINAL CORE OCCURS AMONG THE TRIALS',788,sea)
arrow([(984,360),(984,401)],sea)
for x,h,a in [(984,'Restore bevels','Choose edges with two 3kk ends.'),(696,'Split opposite 3 sectors','At 3333 try either diagonal.'),
              (408,'Insert wheels','Try all subsets of 33333 cells.'),(120,'Contract again','Recover the core.')]:
    node(x,401,164 if x==120 else 256,55,h,a,sea,'wash',14.8,13.1)
right(856,824,428,sea);right(568,536,428,sea);right(280,202,428,sea)
branch(120,456,[216,600,984],492,col=sea)
for x,h,a in [(216,'Angular certificate',['Match every shared fold. Strict spherical links','glue to a sphere. Only a model 3535 contact','admits the opening diagonal.']),
              (600,'Positive edge lengths',['Close every face with shared positive lengths.','Add each cut length to both adjacent sides.','The resulting support function realizes the fan.']),
              (984,'At least one B',['On a face with labels from {3, 6}, keep exactly','one acute corner. Replacing every other 3','by 66 produces the word 36666.'])]:
    node(x,492,356,92,h,a,sea,'paper',15.7,13.25)
branch([216,600,984],584,600,613,col=sea)
node(600,613,704,56,'Feasible opening sets',
     'A separating row forces a choice. A strict balance spanning all free columns permits every remaining subset.',sea,'wash',16,13.1)
down(600,669,698,sea)
node(600,698,704,62,'Burnside’s lemma counts unmarked types',
     'A symmetry fixes an opening exactly when the selected contacts form a union of its cycles.',sea,'dark',17,13.35)
text(38,713,'Largest single example','bd',13.6,muted,'left')
text(38,732,'30 sites reduce to directed','reg',12.8,muted,'left')
text(38,749,'cycles on six vertices.','reg',12.8,muted,'left')
text(1162,718,'6,169,903 orbits','num',16,sea,'right')
text(1162,739,'Already included in the','reg',12.8,muted,'right')
text(1162,755,'seven-word total.','reg',12.8,muted,'right')
source('The original faces may vary in size. These tests preserve the whole angle class.   /   fusion.py, wheels.py, bevels.py, openings.py')

page(3,'One search covers all seven words','LARGEST LABEL AT MOST SIX',
     'T, R, P and H are the constant words of sizes 3, 4, 5 and 6. The mixed words are A = 3636, Z = 3366 and B = 36666.','Proposition 4   /   §§4, 5')
section(38,132,'A    /    EXHAUST THE ANGULAR BASES',532)
section(632,132,'B    /    RESTORE, CERTIFY AND COUNT',530,sea)
node(304,148,532,60,'148 ordered vertex stars of degrees 3 to 5',
     'Each defect is at least 12°. A sphere therefore has at most 60 vertices.',royal,'wash',16,13.6)
down(304,208,232)
node(304,232,532,60,'14,768 preliminary collars become 5,560',
     'Propagate 128 cosine intervals around faces and across each edge.',royal,'paper',16,13.6)
branch(304,292,[166,442],322)
node(166,322,256,99,'695 direct starts',['101 H collars, then all 594 B collars.','Forbid earlier starting collars.','6,895 marked maps'],royal,'wash',15.4,13)
node(442,322,256,99,'501 precursor starts',['B is absent. Allow three H collars.','Mark a T, A or Z that becomes B.','20,251 marked maps'],royal,'wash',15.4,13)
branch([166,442],421,304,451)
node(304,451,532,83,'Grow at the half-edge with the fewest possible mates',
     ['Pair it on the rim or attach a whole vertex star. Check disk defect,','fold compatibility, partial words and every forced length equation.'],royal,'paper',15.7,13.5)
down(304,534,559)
node(304,559,532,57,'27,146 marked maps become 7,476 unrooted maps',
     'Compare full dart codes in both orientations.',royal,'wash',15.75,13.6)
down(304,616,641)
node(304,641,532,64,'644 candidates remain',
     'Exclude 62 without B potential, 2,559 by intervals and 4,211 by flat links.',royal,'dark',16.5,13.2)
arrow([(571,673),(601,673),(601,178),(629,178)],sea)
node(897,148,530,60,'22,203 inverse choices',
     'Restore bevels, diagonals and wheels. Remove duplicate labelled maps.',sea,'wash',16,13.4)
down(897,208,232,sea)
node(897,232,530,77,'5,544 ordinary cores pass all tests',
     ['Every survivor has a strict link certificate and a positive opening with B.','Contracting them back leaves 593 contributing bases.'],sea,'paper',16,13.35)
branch(897,309,[758,1036],337,col=sea)
node(758,337,252,61,'223 five-word bases','Only T, R, P, A and Z',sea,'wash',15.2,13.5)
node(1036,337,252,61,'370 other bases','Each contains B or H.',sea,'wash',15.2,13.5,to=6)
for x in [758,1036]:down(x,398,422,sea)
tab(632,422,['Base / uncut lengths','Bases','Cores','PP types'],
    [['Five words, positive','154','2,155','27,885,317'],['Five words, infeasible','69','902','1,137,852'],
     ['B or H, positive','253','1,532','955,638'],['B or H, infeasible','117','955','339,841']],[217,82,83,148],28)
down(897,562,589,sea)
node(897,589,530,58,'Count openings under core symmetries',
     'An infeasible uncut base can have many realizable openings.',sea,'paper',16,13.6,2)
down(897,647,672,sea)
node(897,672,530,63,'30,318,648 types','593 bases   /   5,544 ordinary cores',sea,'dark',20,13.6,ser=True)
label(38,733,'COVERAGE',royal,'left')
text(38,754,'1,196 completed starts    /    274,465,726 search nodes    /    0 unfinished starts','reg',13.4,ink,'left')
source('The two start ranges cover all bases, even those without B, H or Z.   /   seven/all.py, seven/finish.py, openings.py')
page(4,'Closing octagons and the three largest sizes','DIRECT GEOMETRIC SEARCHES',
     'A trivalent corner fixes a fold. Without such a corner, the proof checks the full interval of possible folds.','Theorem 6   /   §§6, 8')
section(38,132,'OCTAGONS    /    UPPER BOUND',550)
section(632,132,'SIZES 12, 16, 20    /    SMALLER CAP PROBLEMS',530)
node(313,150,550,59,'161,580 cyclic lists become 69 rings',
     'Intersect fold domains at both ends of each octagon edge.',royal,'wash',16,13.6)
branch(313,209,[170,456],239)
node(170,239,264,106,'60 anchored rings',['44 return with the correct fold.','964 whole-face assignments','465 pass the exposed rim test.'],royal,'paper',15.6,13.1)
node(456,239,264,106,'9 without an anchor',['One uniform ring, seven mixed','rings and one alternating ring.','Exact and interval tests give no B.'],muted,'paper',15.6,13.1)
down(170,345,370)
node(170,370,264,78,'Walk from the rim',['371 closed maps, 282 with B.','One open crown remains.'],royal,'wash',15.4,13)
right(302,324,409)
node(456,370,264,78,'Remove the crown',['Replace it by its octagonal rim.','This lowers the face count.'],royal,'wash',15.4,13)
branch([170,456],448,313,476)
node(313,476,550,62,'Induction closes the remaining gap',
     '45 attachments to 38 parents yield 42 children, all among the 282.',royal,'paper',15.6,13.6)
down(313,538,565)
node(313,565,550,79,'Independent constructions give the lower bound',
     ['198 cube constructions and two cupola choices for each of 42 shells','give exactly the same 282 unrooted maps. No pentagon P occurs.'],sea,'wash',16,13.6)
down(313,644,679,sea)
node(313,679,550,67,'282 types','11 angular bases   /   282 cores   /   one type per core',sea,'dark',20,13.6,ser=True)
node(897,150,530,59,'Reduce the collar to a plane section',
     'An alternating triangle and trapezoid collar leaves a cap of half the size.',royal,'wash',16,13.2)
down(897,209,239)
node(897,239,530,87,'26 binary bracelets of triangles and trapezoids',
     ['The cap alternates T or Z with rectangles or pentagons.','Two opposite search orders give the same marked caps.'],royal,'paper',15.5,13.5)
down(897,326,355)
tab(632,355,['Size / panel','Starts','Closed caps','With B'],[
   ['12   /   rectangle','4','4','1'],['16   /   rectangle','6','2','0'],
   ['20   /   rectangle','8','2','0'],['20   /   pentagon','8','144','119']],[195,88,142,105],28,royal)
down(897,495,521)
node(897,521,530,65,'152 marked caps give 120 with B',
     'Check algebraic lengths, spatial closure and strict support. Restore the collar.',sea,'paper',16,13.2)
branch(897,586,[713,897,1081],615,col=sea)
for x,t,b in [(713,'Size 12','1 type'),(897,'Size 16','0 types'),(1081,'Size 20','112 + 7 types')]:
    node(x,615,162,47,t,b,sea,'wash',14.2,13.3)
branch([713,897,1081],662,897,690,col=sea)
node(897,690,530,56,'120 types','2 angular bases   /   3 cores   /   no decagon occurs',sea,'dark',19,13.3,ser=True)
source('Earlier large-face collar lemmas give the plane sections. The searches admit B throughout.   /   eight/eight.py, eight/continuous.py, c20.py')

page(5,'The decagon split','LARGEST LABEL TEN',
     'Paired means that two decagons share an edge in the reduced angular base. A bevel can hide that adjacency in the finished polyhedron.','§§7, 9')
node(207,130,338,78,'91 angular rings',['76 have a trivalent anchor. Of 15 others,','14 are excluded and one fold is fixed.'],royal,'wash',16,13.3)
right(376,422,169)
node(600,130,356,78,'Grow the reduced fan',['Try all compatible face words. Mark a decagon','with the most decagonal neighbours.'],royal,'paper',16,13.3)
right(778,824,169)
node(993,130,338,78,'247 direct terminals',['173 paired and 74 unpaired.','One additional open disk is a crown.'],royal,'wash',16,13.45)
branch(993,208,[313,887],242)
node(313,242,550,80,'Unpaired bases   /   replace the open crown',
     ['Its ten walls alternate Z and R. A parallel plane cuts out a decagonal seat.','The same open crown cannot recur there. Try both reattachment phases.'],sea,'wash',16,13.25)
node(887,242,550,80,'Paired bases   /   all 173 occur directly',
     ['A maximally adjacent decagon avoids the open crown. All 91 trial','reattachments to paired parents preserve a decagon adjacency.'],gold,'wash',16,13.45)
for x,col in ((313,sea),(887,gold)):
    for a,b in ((322,349),(416,445),(532,561),(646,677)):down(x,a,b,col)
node(313,349,550,67,'195 distinct unpaired candidates',
     'Take the union of the 74 direct terminals and 136 crown reattachments.',sea,'paper',16,13.4)
node(887,349,550,67,'Each uncut base has a positive realization',
     'It has no B. Its only inverse sites are disjoint decagon edges.',gold,'paper',16,13.4)
node(313,445,550,87,'2,951 inverse choices give 840 codes',
     ['103 cannot give B and 193 have conflicting folds.','The remaining 544 cores reduce to 119 contributing bases.'],sea,'paper',16.5,13.7)
node(887,445,550,87,'Bevel any subset of eligible edges',
     ['A shallow bisector cut at each edge removes equilateral tips.','For B, leave exactly one acute corner on a face with labels from {3, 6}.'],gold,'paper',16.5,13.6)
node(313,561,550,85,'Certify the 544 cores',
     ['All 1,461 optional sites meet their fold conditions. Test shared lengths,','including decagonal closure. Count openings under core symmetries.'],sea,'wash',16,13.5,2)
node(887,561,550,85,'Count bevel sets under base symmetries',
     ['17,124,416 have only T22. Another 67,851 have only Q25.','The 5,724,448 carrying both markings count once.'],gold,'wash',16,13.5)
node(313,677,550,69,'16,850 ordinary types','119 angular bases   /   544 ordinary cores',sea,'dark',20,13.5,ser=True)
node(887,677,550,69,'22,916,715 decorated types','173 angular bases   /   no further ordinary opening',gold,'dark',20,13.5,ser=True)
source('At the acute corner of B, T22 has exterior sectors (10,10) and Q25 has (4,5,4).   /   ten/assemble.py, ten/links.py, ten/count.py, ten/orbits.py')

page(6,'Where the 101 cases enter','VERIFICATION AFTER ENUMERATION',
     'The seven-word search determines the bases first. Comparison with the icosahedral mirror construction then isolates the 101 cases.','§§4, 10')
section(38,132,'SEVEN-WORD RESULT   /   A PARTITION OF TYPES ALREADY COUNTED',694,plum)
section(777,132,'WHOLE-PASS CHECKS',385,plum)
node(385,151,694,60,'593 bases split into 223 five-word bases and 370 containing B or H',
     'The second group gives 2,487 ordinary cores and 1,295,479 types.',royal,'wash',16,13.4)
branch(385,211,[204,566],242,col=plum,dash=True)
node(204,242,332,64,'269 on the mirror arrangement','1,870 cores   /   1,294,698 types',plum,'paper',15.6,13.45)
node(566,242,332,64,'101 outside the arrangement','617 cores   /   781 types',plum,'wash',15.6,13.45)
down(566,306,335,plum)
tab(38,335,['Reduced base','Bases','Cores','PP types'],[
    ['B without H','88','549','709'],['H without B','12','62','66'],['Both B and H','1','6','6']],[313,120,126,135],28,plum)
down(385,447,473,plum)
node(385,473,694,62,'Test each alternating 3535 contact for the required fold',
     'Four cores with three apparent contacts have only one eligible site each.',plum,'paper',15.8,13.6)
xs=[118,296,474,652]
branch(385,535,xs,564,col=plum)
for x,(h,a,b) in zip(xs,[('0 sites','589 cores × 1','589 types'),('1 site','16 cores × 2','32 types'),
                        ('2 sites','8 cores × 4','32 types'),('5 sites','4 cores × 32','128 types')]):
    node(x,564,160,81,h,[a,b],plum,'wash',15.4,13.4)
branch(xs,645,385,676,col=plum)
node(385,676,694,69,'781 distinct maps verified one by one',
     'Every eligible subset works here. Each map closes with positive sides and contracts back to its core.',plum,'dark',18.3,13.25)
node(969,151,386,80,'53,252,615 types',['Generated from the residual alphabet.','The historical catalogues enter only below.'],ink,'dark',17,13.6)
down(969,231,266,plum,True)
node(969,266,386,87,'Compare the ordinary branch',['The 725 bases and 6,373 ordinary cores agree','as full dart codes, including reflection.','Every individual opening count agrees.'],plum,'paper',15.3,13.3)
down(969,353,387,plum,True)
node(969,387,386,87,'Recount the decorated branch',['The icosahedral graph calculation reproduces','T22 only, Q25 only and their intersection.','The union again gives 22,916,715.'],plum,'paper',15.3,13.3)
down(969,474,509,plum,True)
node(969,509,386,87,'Check the five-word subfamily',['154 positive and 69 infeasible uncut bases','give the same 3,057 cores as the earlier','five-word calculations.'],plum,'paper',15.3,13.3)
rect(776,637,386,108,light[muted],6)
label(794,661,'TWO DIFFERENT COUNTS OF 101',ink,'left')
for j,txt in enumerate(['The 101 H collars on sheet 03 are search starts.','The 101 bases here are completed angular maps.','Neither count is added to the census.']):
    text(794,684+19*j,txt,'reg',13.4,ink,'left',351)
source('The checks do not supply candidates to the proof.   /   complete.py, decorated/count.py, seven/explicit.py, cases-101.tsv and types-101.jsonl.gz')
doc.save()
print(dest)
print('Layout diagnostics',log)
assert not log
