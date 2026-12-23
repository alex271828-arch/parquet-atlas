"""Breadth-first inventory of marked-bar and four-anchor closures from the contact torus."""
import argparse,json
from itertools import combinations
from pathlib import Path
from search import recognize,digest

def main(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces'];models=recognize(fs);V=set().union(*map(set,fs))
    def chord(x,y):return (x,y) if x<y else (y,x)
    bars={chord(x,y) for f in fs for x,y in combinations(f,2)}
    results=[]
    for model in models:
        m=model['roles'];seed=set(model['pinned_pentagon'])|set(model['opposite_pentagon'])|{m['p']}
        # Regular-face completion is available for any three distinct labels;
        # with empty or rank-deficient geometric pivots the numerical solver
        # still has to leave them open or employ a different pivot.
        def advance(K,v):
            N=set(K)|{v};derived=set();panels=[]
            while True:
                f=next((f for f in fs if len(set(f)&N)>=3 and set(f)-N),None)
                if f is None:break
                new=set(f)-N;derived.update(chord(i,j) for i in f for j in f if i!=j and (i in new or j in new))
                N.update(new);panels.append(f)
            return frozenset(N),derived,panels
        initial_known={chord(x,y) for x,y in combinations(seed,2)}
        levels=[{frozenset(seed):[]}];receipts=[]
        for depth in range(1,7):
            current=levels[-1];nxt={};four=[];extra=[]
            for K,path in current.items():
                for v in sorted(V-K):
                    anchors=[u for u in sorted(K) if chord(u,v) in bars]
                    if len(anchors)<3:continue
                    if len(anchors)>=4:four.append(dict(path=path,vertex=v,anchors=anchors))
                    N,derived,panels=advance(K,v)
                    newbars={chord(i,j) for i in (N-K) for j in N if i!=j and chord(i,j) in bars}
                    extra_bars=newbars-derived-{chord(v,u) for u in anchors}
                    if extra_bars:extra.append(dict(path=path+[v],panels=panels,unchecked=sorted(extra_bars)))
                    if N not in nxt:nxt[N]=path+[v]
            receipts.append(dict(depth=depth,reachable_sets=len(nxt),four_anchor_candidates=four,other_bar_candidates=extra))
            levels.append(nxt)
        results.append(dict(initial_hinges=[m['o'],[m['e'],m['x']]],role_map=m,known=sorted(seed),
                            initial_required_chords=sorted(initial_known&bars),levels=receipts))
    with a.out.open('x') as f:json.dump(dict(scope='Complete combinatorial BFS for this seed through six signed sphere placements. Pure reach is not a proof of independence. Other construction rules may yield shorter loops.',face_sha256=digest(raw),charts=results),f,indent=2)
    print([(x['depth'],x['reachable_sets'],len(x['four_anchor_candidates']),len(x['other_bar_candidates'])) for x in results[0]['levels']])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('out',type=Path);main(p.parse_args())
