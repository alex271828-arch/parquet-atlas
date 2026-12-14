"""Write the illustrated AMS-LaTeX catalogue of connected contact graphs."""
from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import re

import igraph


HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "parquet-pass-b-union"
LABELS = "NABCDEabcdeS"


def host_graph():
    edges = []
    for i in range(5):
        a, b = 1 + i, 6 + i
        edges.extend([(0, a), (11, b), (a, 1 + (i+1) % 5), (b, 6 + (i+1) % 5),
                      (a, b), (a, 6 + (i-1) % 5)])
    return igraph.Graph(12, edges)


def graph_key(graph):
    canonical = graph.permute_vertices(graph.canonical_permutation())
    return graph.vcount(), tuple(sorted(tuple(sorted(e)) for e in canonical.get_edgelist()))


def cards():
    atlas = json.loads((OUT / "contact-atlas.json").read_bytes())
    html = (OUT / "catalogue.html").read_text()
    payload = json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>',
                                   html, re.S).group(1))
    # The existing project catalogue supplies tested planar layouts, in the
    # intrinsic (canonical) labelling of each graph.
    layouts = {(row["n"], tuple(map(tuple, row["edges"]))): row["points"]
               for row in payload["groups"] if row["components"] == 1}
    rows = {}
    for item in atlas["classes"]:
        if item["components"] == 1:
            graph = igraph.Graph(item["pentagons"], item["canonical_edges"])
            key = graph_key(graph)
            assert key not in rows
            rows[key] = (item, graph)
    host = host_graph()
    assert host.isomorphic(igraph.Graph(12, atlas["icosahedron_edges"]))
    reps = {}
    for n in range(2, 13):
        for subset in combinations(range(12), n):
            sub = host.induced_subgraph(subset)
            if sub.is_connected():
                reps.setdefault(graph_key(sub), subset)
    assert reps.keys() == rows.keys() and len(rows) == 56
    prepared = []
    counts = Counter()
    for key, subset in sorted(reps.items(), key=lambda kv: (kv[0][0], len(kv[0][1]), kv[1])):
        item, graph = rows[key]
        # The lexicographically least isomorphism also fixes labels on a drawing.
        maps = graph.get_isomorphisms_vf2(host.induced_subgraph(subset))
        mapping = min(tuple(subset[m.index(i)] for i in range(len(m))) for m in maps)
        edges = [tuple(e) for e in item["canonical_edges"]]
        induced = set(host.induced_subgraph(subset).get_edgelist())
        assert {tuple(sorted((subset.index(mapping[a]), subset.index(mapping[b])))) for a, b in edges} == induced
        counts[len(subset)] += 1
        ident = f"{len(subset)}.{counts[len(subset)]:02}"
        prepared.append((ident, subset, mapping, edges, layouts[len(subset), tuple(edges)],
                         len(item["cores"])))
    assert sum(r[-1] for r in prepared) == 2383
    return prepared


def drawing(points, mapping, edges):
    n = len(points)
    neighbors = [[] for _ in mapping]
    for u, v in edges:
        neighbors[u].append(v)
        neighbors[v].append(u)
    if len(edges) == n-1 and max(map(len, neighbors)) <= 2:
        tip = min((i for i, row in enumerate(neighbors) if len(row) == 1), key=mapping.__getitem__)
        path = [tip]
        while len(path) < n:
            path.append(next(v for v in neighbors[path[-1]] if v not in path))
        points = [(path.index(i), 0.) for i in range(n)]
    if n == 12:
        # The full Schlegel drawing has a triangular hull. Expand the interior
        # about its center while keeping the whole map inside that triangle.
        from scipy.spatial import ConvexHull
        hull = set(ConvexHull(points).vertices)
        center = [sum(points[i][j] for i in hull)/len(hull) for j in range(2)]
        points = [p if i in hull else [c+1.3*(x-c) for c, x in zip(center, p)]
                  for i, p in enumerate(points)]
    xs, ys = zip(*points)
    mx, my = (max(xs)+min(xs))/2, (max(ys)+min(ys))/2
    # Fit, with shorter diameters for sparse graphs in the first few rows.
    height = 40 if n == 12 else min(29, 9+2*n)
    scale = min(min(48, 4+6*n)/max(0.01, max(xs)-min(xs)),
                height/max(0.01, max(ys)-min(ys)))
    xy = [((x-mx)*scale, (my-y)*scale) for x, y in points]
    sep = min(math.dist(xy[i], xy[j]) for i, j in combinations(range(n), 2))
    assert sep > 2.8
    size = min(4.5, sep*.84)
    half_height = 22 if n == 12 else 16
    result = [r"\begin{tikzpicture}[x=1mm,y=1mm]",
              rf"\path[use as bounding box] (-26,-{half_height}) rectangle (26,{half_height});"]
    for i, (x, y) in enumerate(xy):
        result.append(rf"\coordinate (p{i}) at ({x:.3f},{y:.3f});")
    result.extend(rf"\draw[edge] (p{a}) -- (p{b});" for a, b in edges)
    result.extend(rf"\node[point,minimum size={size:.2f}mm] at (p{i}) {{{LABELS[v]}}};"
                  for i, v in enumerate(mapping))
    result.append(r"\end{tikzpicture}")
    return "\n".join(result)


PREAMBLE = r"""\documentclass[11pt]{amsart}
\usepackage[letterpaper,left=.57in,right=.57in,top=.49in,bottom=.52in]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern,tikz}
\definecolor{ink}{HTML}{152F38}
\definecolor{teal}{HTML}{00645F}
\definecolor{line}{HTML}{49636C}
\definecolor{pale}{HTML}{D3E1E0}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\color{ink}
\tikzset{edge/.style={draw=line,line width=.53pt},
point/.style={circle,inner sep=.15pt,fill=white,draw=teal,line width=.62pt,
text=ink,font=\ttfamily\fontsize{6.2}{7}\selectfont}}
\newcommand{\pageheading}[2]{{\sffamily\bfseries\color{teal}\fontsize{10}{12}\selectfont
 PASS B\quad / \quad CONNECTED CONTACT GRAPHS\hfill #1 OF 5}\par\vspace{4pt}
 {\sffamily\bfseries\fontsize{20}{23}\selectfont #2\par}\vspace{2pt}}
\newcommand{\panel}[5]{\begin{minipage}[t]{.306\linewidth}
{\color{pale}\rule{\linewidth}{.6pt}}\par\vspace{2pt}
{\sffamily\bfseries #1\hfill\color{teal}#2}\par
{\ttfamily\small #3}\hfill{\sffamily\footnotesize #4}\par
{\centering #5\par}
\end{minipage}}
\begin{document}
"""

INTRO = r"""The 56 graphs are the connected induced subgraphs of the icosahedral graph
on at least two vertices, up to isomorphism. Each vertex represents a \(5^5\)
face incident to an ordinary opening; each edge represents one opening site.
The 2,383 cores are unmarked, with reflections identified.\par
\smallskip
{\small The labelled host has poles \texttt{N}, \texttt{S} and cycles
\texttt{ABCDE}, \texttt{abcde}. Each pole meets its own cycle.
Each upper letter meets its lowercase mate and its predecessor on the lower
cycle (thus \texttt{A} meets \texttt{a}, \texttt{e}). The letters under each
graph ID specify its induced vertex subset.}\par
\medskip"""


def main():
    catalogue = cards()
    ranges = [(2,5), (6,6), (7,7), (8,8), (9,12)]
    result = [PREAMBLE]
    for page, (lo, hi) in enumerate(ranges, start=1):
        rows = [r for r in catalogue if lo <= len(r[1]) <= hi]
        title = (f"Graphs on {lo} vertices" if lo == hi else f"Graphs on {lo} to {hi} vertices")
        if page > 1:
            result.append(r"\newpage")
        result.append(rf"\pageheading{{{page}}}{{{title}}}")
        result.append(rf"{{\sffamily {len(rows)} graph types \(\cdot\) {sum(r[-1] for r in rows):,} cores}}\par\medskip")
        if page == 1:
            result.append(INTRO)
        for start in range(0, len(rows), 3):
            panels = []
            for ident, subset, mapping, edges, coords, count in rows[start:start+3]:
                vertices = "".join(LABELS[i] for i in subset)
                core_label = f"{count:,} core" + ("s" if count != 1 else "")
                edge_label = f"{len(edges)} edge" + ("s" if len(edges) != 1 else "")
                panels.append(rf"\panel{{{ident}}}{{{core_label}}}{{{vertices}}}{{{edge_label}}}{{{drawing(coords,mapping,edges)}}}")
            result.append(r"\hspace{0pt}\hfill ".join(panels))
            if len(panels) < 3:
                result.append(r"\hfill\mbox{}")
            result.append(r"\par\vspace{3pt}")
    result.append(r"\end{document}")
    (HERE / "parquet_pass_b_connected_contacts.tex").write_text("\n".join(result) + "\n")


if __name__ == "__main__":
    main()
