"""Generate AMS-LaTeX register pages, using the standalone dictionary."""
from collections import defaultdict
from pathlib import Path
from parquet_one_diamond import forms,catalogue,DISK,EDGES


def draw(f,size=41):
    cells=DISK+f['complement']
    xy=f['xy']
    letters=dict(zip(f['faces'],f['letters']))
    def point(q):
        x,y=q
        return f'({x:.5f},{1-y:.5f})'
    def shape(i):
        return '--'.join(point(xy[v]) for v in cells[i][0])+'--cycle'
    def center(vs):
        return [sum(xy[v][i] for v in vs)/len(vs) for i in range(2)]
    out=[r'\begin{tikzpicture}[x=%dmm,y=%dmm,line join=round]'%(size,size)]
    out.append(r'\path[use as bounding box](0,0)rectangle(1,1);')
    outer=f['outer']
    n=size/41
    for i,(vs,word) in enumerate(cells):
        if i==outer:continue
        col='mint' if i<4 else 'blue' if i in letters else 'sand' if i in [6,7,8] else 'pale' if len(set(word))>1 else {3:'white',4:'mauve',5:'blue',6:'ice',10:'ice'}[word[0]]
        out.append(r'\filldraw[draw=ink,fill=%s,line width=%.3fpt]%s;'%(col,.355*n,shape(i)))
        c=center(vs)
        if i in letters:
            txt=letters[i]
            sty=r'circle,fill=white,draw=sea,line width=.38pt,minimum size=%.2fmm,'%(3.35*n) if txt in f['eligible'] else ''
            out.append(r'\node[%sinner sep=0pt,text=ink,font=\sffamily\bfseries\fontsize{%.1f}{9}\selectfont] at %s {%s};'%(sty,7.3*n,point(c),txt))
        if 3 in word and 6 in word:
            for j,v in enumerate(vs):
                if word[j]==3:
                    p=[(2.6*x+y)/3.6 for x,y in zip(xy[v],c)]
                    out.append(r'\fill[steel]%s circle(%.2fmm);'%(point(p),.26*n))
    out.append(r'\draw[ink,line width=%.3fpt]%s;'%(.75*n,shape(outer)))
    positions={k:set(cells[i][0]) for i,k in letters.items()}
    for a,b in EDGES[f['shape']].split():
        v,=positions[a]&positions[b]
        out.append(r'\filldraw[draw=white,line width=.35pt,fill=orange]%s circle(%.2fmm);'%(point(xy[v]),.77*n))
    out.append(r'\end{tikzpicture}')
    return '\n'.join(out)


def plate(f,types):
    ff=f['form']
    parts=[r'\begin{minipage}[t][67mm][t]{.485\linewidth}\vspace{0pt}\raggedright']
    def add(s):parts.append(s+'\n')
    add(r'{\color{rule}\hrule height .7pt}\vspace{3pt}')
    cnt=len({i for n,i in types})
    add(r'{\sffamily\bfseries\color{sea}Form %02d\hfill\small %s $\cdot$ %s}\par'%(
        ff,'1 core' if cnt==1 else f'{cnt} cores','1 type' if len(types)==1 else f'{len(types)} types'))
    gr=[]
    for p in f['symmetries']:
        if p.startswith('CBAD'):gr.append('x')
        elif p.startswith('ADCB'):gr.append('y')
    assert 2**len(gr)==len(f['symmetries'])
    lab=r'\langle '+','.join(gr)+r'\rangle' if gr else '1'
    outside=(DISK+f['complement'])[f['outer']]
    vertices,w=outside
    if len(set(w))==1:
        code=r'%s^{%s}'%(w[0],len(w)) if w[0]!=10 else r'10^{10}'
    else:
        coords=[f['xy'][v] for v in vertices]
        start=min(range(len(vertices)),key=lambda i:(coords[i][1],coords[i][0]))
        orient=1 if sum(x*y2-x2*y for (x,y),(x2,y2) in zip(coords,coords[1:]+coords[:1]))>0 else -1
        code=''.join(str(w[(start+orient*i)%len(vertices)]) for i in range(len(vertices)))
    add(r'{\footnotesize\color{steel}Template %s\quad $G=%s$\hfill Outer $%s$}\par\smallskip'%(f['template'],lab,code))
    add(r'\begin{minipage}[c]{.485\linewidth}\centering')
    add(draw(f))
    add(r'\end{minipage}\hfill\begin{minipage}[c]{.502\linewidth}\raggedright\fontsize{8.7}{10.7}\selectfont')
    add(r'{\sffamily\bfseries\color{sea}'+('Exact tip set' if f['full_only'] else 'Maximal tip sets')+r'}\par')
    add(', '.join('$'+m+'$' for m in f['maximal'])+r'\par\smallskip')
    add(r'{\sffamily\bfseries\color{sea}Openings}\par')
    if not f['conditions']:
        add('All subsets allowed.' if not f['full_only'] else 'No contacts left.')
    else:
        for key,(kind,l,r) in f['conditions'].items():
            s=key or r'\varnothing'
            rule=','.join(l)
            if kind=='sync':rule+=r'\leftrightarrow '+','.join(r)
            else: rule=r'\mathrm{hit}\ '+rule
            add(r'{\fontsize{7.7}{10.5}\selectfont$\color{steel}'+s+r'$\enspace$'+rule+r'$}\par')
    add(r'\end{minipage}\par\smallskip')
    shape={4:'Diamond',5:'Separate edge',6:'Two leaves',7:'One leaf'}[f['shape']]
    rng=f'{types[0][0]:,}--{types[-1][0]:,}' if len(types)>1 else f'{types[0][0]:,}'
    add(r'{\footnotesize\sffamily\color{steel}%s\hfill %s %s}\par'%(shape,'Types' if len(types)>1 else 'Type',rng))
    add(r'\end{minipage}')
    return ''.join(parts).rstrip()


def generate():
    fs=forms()
    types=defaultdict(list)
    for n,(i,f,s,o) in enumerate(catalogue(fs),1):
        types[f['form']].append((n,i))
    output=[]
    for j in range(0,83,6):
        items=fs[j:j+6]
        output.append(r'\newpage\banner{%d}{ILLUSTRATED REGISTER}{Forms %02d--%02d}'%(4+j//6,j+1,j+len(items)))
        output.append(r'\sm{Choose any subset of a listed maximal set, unless an exact set is required. Only restricted openings are shown. The first entry on each rule line is the tip set. Page 3 explains the symbols.}')
        for h in range(0,len(items),2):
            output.append(r'\noindent'+r'\hfill'.join(plate(f,types[f['form']]) for f in items[h:h+2])+r'\par')
        output.append(r'\sm{The orange dots mark contacts. A ring marks a locally eligible tip. The exterior region is one face.}')
    folder=Path(__file__).resolve().parent
    (folder/'parquet_one_diamond_plates.tex').write_text('\n'.join(output)+'\n')
    (folder/'parquet_one_diamond_example.tex').write_text(draw(fs[-1],66)+'\n')


if __name__=='__main__':
    generate()
