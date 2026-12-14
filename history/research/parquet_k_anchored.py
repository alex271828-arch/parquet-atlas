"""Rim exclusions for the anchored belts around K, with its fixed catalogue."""
import json
from pathlib import Path
from flint import ctx
from parquet_eleven_55_links import certify as pentagon_apex
from parquet_k_rim import K
from parquet_layer_belts import layer_spokes
from parquet_mixed_chains import tri_cos
from parquet_octagon_rim import rim_cycle, rim_walks, finite_edge_obstruction
from parquet_octagon_rim_pentagons import pentagonal_roof, TRIANGLE, TRAPEZOID, PENTAGON

OUTPUT=Path(__file__).resolve().parents[1]/'output'
GEOMETRIC={8,9,10,46,47,48}


def check(rows):
    report=[]
    for row in rows:
        i=row['index_in_category']
        layers=row['survivors']
        if not layers:
            continue
        belt=tuple(map(tuple,row['corner_states']))
        counts={'belt':i,'assignments':len(layers)}
        report.append(counts)
        if i in GEOMETRIC:
            counts['analysis']='prism sections'
            continue
        spokes=layer_spokes(K,belt)
        if i in (11,12):
            assert belt[:2]==((5,5),(5,5))
            pentagon_apex(((6,6),))
            counts['analysis']='three adjacent pentagons'
        elif i in (49,50):
            assert belt[:3]==((5,3,3),(3,3,5),(5,4)) and belt[5]==(4,5)
            spoke,middle=spokes[0]
            assert spokes[1]==(middle,spoke)
            assert spokes[2][0]==spokes[5][0]==tri_cos(5,4,12,True)
            for layer in layers:
                c=tuple(map(tuple,layer['corner_words']))
                p=tuple(map(tuple,layer['edge_words']))
                assert p[1]==p[5]==PENTAGON and p[2][-1]==p[4][2]==4
                assert c[0] in (TRIANGLE,TRAPEZOID) and c[1] in (TRIANGLE,(3,6,6,3))
                assert p[0] in (TRIANGLE,TRAPEZOID)
                assert TRIANGLE in c[:2] or p[0]==TRAPEZOID
            pentagonal_roof(spoke,middle)
            counts['analysis']='two pentagons flanking crown'
        else:
            for layer in layers:
                p=tuple(map(tuple,layer['edge_words']))
                c=tuple(map(tuple,layer['corner_words']))
                ring=rim_cycle(p,c,spokes)
                assert finite_edge_obstruction(ring) is not None or next(rim_walks(ring),None) is None
            counts['analysis']='incompatible rim'
    return report


if __name__=='__main__':
    with ctx.workprec(192):
        rows=json.loads((OUTPUT/'parquet-k-belts.json').read_text())['belts']
        print(json.dumps(check([r for r in rows if r['category']=='anchored']),indent=2))
