"""Check the two specified Z panels for a cyclic spoke fan against saved fold boxes.

For each marked pair, the previous whole-rim test is replayed with those
two panels fixed. A retained box witnesses passage through this necessary
test; it does not certify a fold or an extension.
"""
from fractions import Fraction
from functools import lru_cache
from multiprocessing import Pool

from flint import arb, ctx
from parquet_c5_anchored import OUT, WORDS, LABELS, load, save
from parquet_c5_anchored_arc_rims import stations as u_stations, routes, route_val, outward, tighten, pair, spokes, tip_hinges, tri_cos
from parquet_c5_five_rims import Belt, V, cyclic_choices
from parquet_c5_five_no_anchor import tagged


def narrow(ring, rows, fixed, h_type):
    slots = [p for i, f in enumerate(ring) for p in [*((i,k) for k in range(len(f)-2)),(i,-1)]]
    indices = [j for j,s in enumerate(slots) if s[1]>=0]
    result = []
    for block,i,j in zip(rows,indices,indices[1:]+[len(slots)+indices[0]],strict=True):
        names = [slots[m%len(slots)] for m in range(i,j+1)]
        keep = []
        for part in block:
            b,e,c,_ = part
            words = (b, *((e,) if e else ()), c) if h_type else (b,*e,c)
            assert len(words)==len(names)
            if all(s not in fixed or fixed[s]==w for s,w in zip(names,words)):
                keep.append(part)
        result.append(keep)
    return result


def replay_u(ring, addresses):
    fixed = {j:route_val(path)[0] for j,path in routes(ring).items()}
    initial = [outward(fixed[j],24) if j in fixed else (Fraction(-1),Fraction(1)) for j in range(5)]
    variables = [j for j,f in enumerate(ring) if len(f)==4 and j not in fixed]
    @lru_cache(None)
    def bounds(address):
        if not address:
            return tighten(ring,initial)
        prev = bounds(address[:-1])[:]
        v = variables[(len(address)-1)%len(variables)]
        lo,hi = prev[v]
        mid = (lo+hi)/2
        prev[v] = (mid,hi) if address[-1] else (lo,mid)
        return tighten(ring,prev)
    for address in addresses:
        box = bounds(tuple(address))
        fs = [fixed[j] if j in fixed else pair(*box[j]) for j in range(5)]
        hinges = []
        for j,f in enumerate(ring):
            l,h=fs[j-1],fs[j]
            hs=(tri_cos(*f,5,False),) if len(f)==2 else (spokes(5,f,l,h) if len(f)==3 else tip_hinges(l,h))
            if hs is None:break
            hinges.extend(hs)
        else:yield address,hinges


def work(task):
    name,pairs,raw_ring,record,no_anchor = task
    with ctx.workprec(160 if name.startswith('U') else 128):
        ring = tuple(map(tuple,raw_ring))
        h_type = name.startswith('H')
        if h_type:
            offset = record['offset']
            ring = ring[offset:] + ring[:offset]
            belt = Belt(ring)
            rows = belt.stations
            cells = record['open_cells']
            if no_anchor:
                rows=tagged(rows)
                cells=[[p] for p in no_anchor['open_cells']]
            replay = ((cell,belt.hinges(cell)) for cell in cells)
        else:
            offset = 0
            rows = u_stations(ring)
            cells = record['open']
            replay = replay_u(ring,cells)
        tests = []
        spoke_ids=[]
        for p in pairs:
            fixed = {}
            for side in ('left','right'):
                i,j = p[side+'_slot']
                fixed[(i-offset)%5,j] = tuple(p[side+'_word'])
            tests.append(narrow(ring,rows,fixed,h_type))
            corner=(p['corner']-offset)%5
            spoke_ids.append(sum(len(f)-1 for f in ring[:corner])+p['spoke'])
        witnesses = [None]*len(tests)
        # A trivalent all-acute star forces cos(dihedral)=1/3. The
        # no-anchor branch also excludes a trivalent outer vertex on
        # each quadrivalent seed spoke.
        tetra = [None]*len(tests)
        want = [not(no_anchor and j>=3) for j in spoke_ids]
        third=arb(1)/3
        for cell,hs in replay:
            if hs is None:continue
            for j,rows_j in enumerate(tests):
                three = want[j] and tetra[j] is None and hs[spoke_ids[j]].overlaps(third)
                if (witnesses[j] is None or three) and cyclic_choices(rows_j,((0,1),),hs,WORDS,LABELS,{w[:2] for w in WORDS},False):
                    if witnesses[j] is None:witnesses[j]=cell
                    if three:tetra[j]=cell
            if all(w is not None for w in witnesses) and all(not v or w is not None for v,w in zip(want,tetra)):break
        return name,dict(pairs=pairs, compatible_box=witnesses, tetra_box=tetra, saved_box_count=len(cells))


def main():
    classified = load(OUT/'parquet-pass-5.json')['belts']
    marked = load(OUT/'parquet-c5-z-spoke-continuations.json.gz')['rows']
    allh = load(OUT/'parquet-c5-five-rims-coupled-8.json.gz')
    allu = load(OUT/'parquet-c5-arc-rims-6.json.gz')
    u_rings = load(OUT/'parquet-c5-anchored-five.json.gz')['groups']['strict_free']
    single={s['number']:s for s in load(OUT/'parquet-c5-five-rim-no-anchors.json.gz')}
    fixed={s['number']:s['groups'] for s in load(OUT/'parquet-c5-five-anchored-exact.json.gz')}
    tasks = []
    for k,r in marked.items():
        if not r['dead'] or k=='Q932':continue
        i=int(k[1:])
        if k[0]=='H':
            record=allh[i-1]
            ring=record['ring']
            assert ring==classified[k]['fans']
        else:
            record=allu[i-1]
            ring=u_rings[i-1]
            assert ring==classified[k]['fans']
        no_anchor=single.get(i) if k[0]=='H' else None
        if no_anchor:assert fixed[i]==[]
        tasks.append((k,r['indexed_vulnerable_pairs'],ring,record,no_anchor))
    with Pool(5) as pool:
        results={}
        for k,r in pool.imap_unordered(work,tasks):
            results[k]=r
            print(k,[c is not None for c in r['compatible_box']],flush=True)
    save(OUT/'parquet-c5-z-spoke-saved-rims.json.gz',results)

if __name__=='__main__':main()
