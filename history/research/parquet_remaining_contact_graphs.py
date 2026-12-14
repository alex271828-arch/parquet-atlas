"""Generate the illustrated contact index for the remaining 5,517 cores.
Run with python3.10 research/parquet_remaining_contact_graphs.py, then tectonic.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement
import gzip
import json
from pathlib import Path
import igraph

from parquet_pass_b_connected_contacts import OUT, HERE, LABELS, cards, drawing, host_graph, graph_key

LETTERS = 'ABCDEFGHI'


def read(path):
    return json.load((gzip.open if path.suffix == '.gz' else open)(path, 'rt'))


def shapes(host):
    """Return the connected shapes, each with the possible omitted edge counts."""
    result = {}
    vs = set(range(host.vcount()))
    for n in range(2, len(vs)+1):
        for subset in combinations(sorted(vs), n):
            sub = host.induced_subgraph(subset)
            if sub.is_connected():
                omitted = host.induced_subgraph(sorted(vs.difference(subset)))
                result.setdefault(graph_key(sub), set()).add(omitted.ecount())
    # A wheel shape can have several embeddings. A single witness suffices.
    return {k: max(counts) for k, counts in result.items()}


def index():
    host = host_graph()
    connected = shapes(host)
    wheel = shapes(host.induced_subgraph(range(6)))
    assert len(wheel) == 9 and len(connected) == 56
    order = sorted(wheel, key=lambda k: (k[0],len(k[1])))
    letters = dict(zip(order, LETTERS))
    assert [(k[0],len(k[1])) for k in order] == [
        (2,1),(3,2),(3,3),(4,3),(4,4),(4,5),(5,5),(5,7),(6,10)]
    active = {letters[k] for k in order if wheel[k]}
    assert active == set('ABCDF')
    pairs = {a+b for a,b in combinations_with_replacement(LETTERS,2)
             if {a,b} & active and a+b != 'CE'}
    ico = set(read(OUT/'icosahedral-vertex-families.json')['core_of_subset_orbit'].values())
    rot = {k for r in read(OUT/'double-wheel-vertex-families.json')['families'].values()
           for k in r['choices']}
    fibers = read(OUT/'ordinary-core-union.json')['fibers']
    keys = set(fibers) - ico - rot
    assert (len(ico),len(rot),len(keys)) == (77,779,5517)
    late = Counter(r['core'] for r in read(OUT.parent/'parquet-construction-roots.json.gz')['types'].values())
    assert sum(late[k] for k in keys) == 3040
    groups = [{}, {}, {}]
    seen = set()
    for r in read(OUT/'contact-atlas.json')['classes']:
        ids = keys.intersection(r['cores'])
        if not ids:
            continue
        assert not seen.intersection(ids)
        seen.update(ids)
        g = igraph.Graph(r['pentagons'],r['canonical_edges'])
        parts = [graph_key(g.induced_subgraph(s)) for s in g.connected_components()]
        k = len(parts)
        key = parts[0] if k == 1 else ''.join(sorted(letters[p] for p in parts))
        assert key not in groups[k]
        groups[k][key] = len(ids), sum(fibers[j]['types'] + late[j] for j in ids)
    assert seen == keys
    assert groups[0] == {'':(1823,1823)}
    assert groups[1].keys() == {k for k,v in connected.items() if v}
    assert groups[2].keys() == pairs
    totals = [(len(g),*map(sum,zip(*g.values()))) for g in groups]
    assert totals == [(1,1823,1823),(51,2280,1167704),(34,1414,1341363)]
    return groups[1],groups[2]


PRE = r"""\documentclass[11pt]{amsart}
\usepackage[letterpaper,left=.60in,right=.60in,top=.53in,bottom=.50in]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern,tikz,booktabs,microtype}
\usepackage[hidelinks,pdftitle={The 86 contact graphs of the remaining pass B cores}]{hyperref}
\definecolor{ink}{HTML}{132E43}
\definecolor{sea}{HTML}{006A68}
\definecolor{line}{HTML}{43677A}
\definecolor{pale}{HTML}{BAD6DC}
\definecolor{amber}{HTML}{AD4E15}
\color{ink}
\pagestyle{empty}\AtBeginDocument{\thispagestyle{empty}}
\setlength{\parindent}{0pt}
\raggedbottom
\tikzset{edge/.style={draw=line,line width=.59pt},
point/.style={circle,inner sep=.15pt,fill=white,draw=sea,line width=.65pt,
text=ink,font=\ttfamily\fontsize{7}{7}\selectfont}}
\newcommand{\banner}[3]{{\sffamily\bfseries\color{sea}\small PARQUET ATLAS\quad /\quad #2\hfill #1 OF 6}\par\vspace{6pt}
{\sffamily\bfseries\fontsize{22}{24}\selectfont #3\par}\vspace{4pt}}
\newcommand{\sub}[1]{\par\vspace{12pt}{\sffamily\bfseries\large\color{sea}#1}\par\smallskip}
\newcommand{\panel}[5]{\begin{minipage}[t]{.311\linewidth}
{\color{pale}\rule{\linewidth}{.7pt}}\par
{\sffamily\bfseries #1\hfill\color{sea}#2}\par
{\ttfamily\small #3}\hfill{\small\sffamily #4}\par
{\centering #5\par}
\end{minipage}}
\newcommand{\cell}[2]{\shortstack[r]{\textcolor{sea}{\bfseries #1}\\[1pt]#2}}
\begin{document}
\banner{1}{PASS B}{The 86 pentagon contact graphs}
{\sffamily\large 5,517 remaining cores\quad $\cdot$\quad 2,510,890 types across all passes}\par\medskip
An ordinary core records the facets and their corner angles after all ordinary openings
have been closed. Place a vertex on each pentagon that participates in a contact.
Join two vertices for each contact of their pentagons, where the angles around the
common point are $60^\circ,108^\circ,60^\circ,108^\circ$ in cyclic order.
Omit isolated pentagons. The edges show all available sites before any openings are chosen.
\begin{center}
\renewcommand{\arraystretch}{1.18}
\begin{tabular*}{.94\linewidth}{@{\extracolsep{\fill}}lrrrr@{}}
\toprule
Contact graph & Shapes & Cores & Pass $B$ types & All types \\
\midrule
Empty & 1 & 1,823 & 1,823 & 1,823 \\
One component & 51 & 2,280 & 1,166,030 & 1,167,704 \\
Two components & 34 & 1,414 & 1,339,997 & 1,341,363 \\
\midrule
\textbf{Total} & \textbf{86} & \textbf{5,517} & \textbf{2,507,850} & \textbf{2,510,890} \\
\bottomrule
\end{tabular*}
\end{center}
\sub{The empty graph}
Each of these 1,823 cores gives exactly one type. A pentagon can still occur on such
a core if it has no ordinary contact with another pentagon.
\sub{One component \hfill pages 3--6}
\begin{minipage}[c]{.61\linewidth}
Select at least two vertices of the icosahedron and keep every edge between selected vertices.
Require the selected graph to be connected and the omitted vertices to contain both ends of
some edge. Up to graph isomorphism this gives precisely the 51 shapes in the catalogue.
\par\medskip
The labelled host has poles \texttt{N}, \texttt{S} and cycles \texttt{ABCDE}, \texttt{abcde}.
Each pole meets its cycle. Each upper letter also meets its lowercase mate and the preceding
lowercase letter. For example, \texttt{A} meets \texttt{a} and \texttt{e}.
\end{minipage}\hfill\begin{minipage}[c]{.36\linewidth}\centering
"""
POST = r"""\par{\small\sffamily The icosahedral graph}
\end{minipage}
\sub{Two components \hfill page 2}
Use two separate pentagonal wheels. The next page shows all nine possible components
and the 34 pairs that occur. The two components may have the same shape.
\sub{What the counts mean}
Each graph groups complete angle-labelled cores up to reflection. Distinct cores can
have the same graph and different symmetries or different feasible openings.
On the following pages the teal counts give the number of cores. The type counts include 3,040 descendants from later passes.
\par\medskip
{\small We removed the 77 icosahedral and 779 paired-rotunda cores from the 6,373
pass-$B$ cores outside the dodecahedral branch. We compared the remaining shapes with
all induced subgraphs of the two hosts. The rules describe the resulting census.}
\newpage
\banner{2}{TWO COMPONENTS}{The 34 unordered pairs}
{\sffamily 1,414 cores $\cdot$ 1,341,363 types}\par\medskip
A pentagonal wheel is a five-cycle with a hub joined to all five vertices.
Select at least two vertices in each of two wheels. In each wheel retain all edges
between selected vertices and require the resulting graph to be connected.
\sub{The nine shapes in one wheel}
\begin{center}
"""
PAIR = r"""
\end{center}
In at least one wheel the omitted vertices must contain an edge. This is possible
for \textbf{A, B, C, D} and \textbf{F}. Of the 45 unordered pairs, 10 fail this condition.
One further pair is absent, \textbf{C} with \textbf{E}, a triangle together with a
triangle carrying a pendant edge.
\sub{Cores and types for each pair}
Read each cell from top to bottom. The first figure counts \textcolor{sea}{\textbf{cores}},
the second counts all types. A dash marks an absent pair. The lower half repeats
the same choices in reverse order and is left blank.
\begin{center}
{\sffamily\small\setlength{\tabcolsep}{2.5pt}
\begin{tabular*}{.98\linewidth}{@{\extracolsep{\fill}}lrrrrrrrrr@{}}
\toprule
 & A & B & C & D & E & F & G & H & I \\ \midrule
"""


def main():
    connected, pairs = index()
    catalogue = cards()
    _,_,mp,es,coords,_ = catalogue[-1]
    host = r'\resizebox{.99\linewidth}{!}{'+drawing(coords,mp,es)+'}'
    # Keep the same letter assignments and wheel illustrations as the pass-B report.
    report = (HERE/'parquet_pass_b_report.tex').read_text()
    key = report[report.index(r'\begin{tikzpicture}[x=6.7mm'):].split(r'\end{tikzpicture}')[0]+r'\end{tikzpicture}'
    key = key.replace('pine','sea').replace('6.7mm','7.6mm').replace(r'\scriptsize\sffamily',r'\small\sffamily\bfseries')
    out = [PRE,host,POST,key,PAIR]
    for i,a in enumerate(LETTERS):
        row = [r'\textbf{'+a+'}']
        for j,b in enumerate(LETTERS):
            if a+b in pairs:
                c,t = pairs[a+b]
                row.append(rf'\cell{{{c:,}}}{{{t:,}}}')
            else:
                row.append('' if i>j else (r'\textcolor{amber}{---}' if a+b == 'CE' else '---'))
        out.append(' & '.join(row)+r' \\[7pt]')
    out.append(r"""\bottomrule
\end{tabular*}}
\end{center}
\sub{Comparing a pentagon with a wheel}
The full wheel \textbf{I} and the pentagon \textbf{G} have the same five partners
and the same core counts for each partner. Adding the hub creates five new contacts,
so their numbers of types differ.
\par\medskip
For example, \textbf{F} is a diamond. Pairing it with the pentagon \textbf{G}
gives 18 cores and 14,112 types. Replacing the pentagon with the full wheel
\textbf{I} gives 18 cores and 417,888 types. The feasibility test must still be
applied to the complete core.
""")
    rows = []
    for ident,ss,mp,es,coords,_ in catalogue:
        k = graph_key(igraph.Graph(len(ss),es))
        if k not in connected:
            continue
        c,t = connected[k]
        core = f'{c:,} core'+('s' if c!=1 else '')
        types = f'{t:,} type'+('s' if t!=1 else '')
        name = ''.join(LABELS[i] for i in ss)
        panel = rf'\panel{{{ident}}}{{{core}}}{{{name}}}{{{types}}}{{{drawing(coords,mp,es)}}}'
        rows.append((len(ss),panel,c,t))
    assert len(rows) == 51
    for page,(lo,hi) in enumerate([(2,5),(6,6),(7,7),(8,10)],3):
        part = [r for r in rows if lo<=r[0]<=hi]
        title = f'Graphs on {lo}'+(f' to {hi}' if lo!=hi else '')+' vertices'
        out.append(rf'\newpage\banner{{{page}}}{{ONE COMPONENT}}{{{title}}}')
        out.append(rf'{{\sffamily {len(part)} shapes $\cdot$ {sum(r[2] for r in part):,} cores $\cdot$ {sum(r[3] for r in part):,} types}}\par\smallskip')
        out.append(r'{\small The letters specify one induced subset. Numbers follow the full pass-$B$ index, so gaps can occur.}\par\smallskip')
        for start in range(0,len(part),3):
            out.append(r'\hfill '.join(r[1] for r in part[start:start+3]))
            out.append(r'\par'+(r'\vspace{7pt}' if len(part)<=12 else ''))
    out.append(r'\end{document}')
    Path(__file__).with_suffix('.tex').write_text('\n'.join(out)+'\n')


if __name__ == '__main__':
    main()
