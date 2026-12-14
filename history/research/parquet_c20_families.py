"""Match a construction for every member of pass 20 to its direct cap certificate."""
from collections import Counter
from itertools import product

from parquet_c20_collar import code, cut_antiprism
from parquet_z_3344_paired_anchors import save
from parquet_z_4433_belt19 import apex, base_structure, bracelet, opened, reference_rotunda
from parquet_z_trivalent_totals import OUT, read


def cupola(truncated):
    rim = tuple(range(10))
    upper = tuple(range(10, 20 if truncated else 15))
    cap = [(upper, (len(upper),)*len(upper))]
    for i in range(10):
        a, b = rim[i], rim[(i+1)%10]
        if truncated:
            vertices = (a, b, upper[(i+1)%10], upper[i])
            word = (4,)*4 if i%2 else (3,3,6,6)
        elif i%2:
            vertices = (a, b, upper[((i+1)//2)%5], upper[i//2])
            word = (4,)*4
        else:
            vertices = (a, b, upper[i//2])
            word = (3,)*3
        cap.append((vertices,word))
    return code(cut_antiprism(cap,rim))


def rotundas():
    # Start from the northern half of the rectified icosahedron.
    faces = reference_rotunda()
    polar, top, tips, upper, across = base_structure(faces)
    def attach(disk):
        rim, = [ring for ring,word in disk if tuple(word)==(10,)*10]
        return code(cut_antiprism([(r,w) for r,w in disk if r!=rim], tuple(rim)))
    result = {}
    binary = list(product((0,1),repeat=5))
    for lower, edge in product(binary,repeat=2):
        if any(lower[i]+edge[i-1]+edge[i]==2 for i in range(5)):
            continue
        word = bracelet(lower,edge)
        if word in result:
            continue
        vertices = {tips[i] for i in range(5) if lower[i]}
        vertices.update(top[(i+1)%5] for i in range(5) if edge[i])
        result[word] = attach(opened(faces,vertices,across))
    return result, attach(apex(faces,polar,top,upper))


def catalogue():
    direct = read('parquet-c20-direct-caps.json')
    assert direct['complete']
    witnesses = {model['closed']:dict(cap_pair=r['pair'], bracelet=r['first_layer'],
                 marked_cap=cap) for r in direct['rows'] for cap,model in r['realized'].items()}
    assert len(witnesses)==direct['distinct_closed_types']
    opened_types, apex_type = rotundas()
    families = [(cupola(False),'cupola',None), (cupola(True),'cut cupola',None)]
    families.extend((k,'rotunda openings',word) for word,k in sorted(opened_types.items()))
    families.append((apex_type,'rotunda with apex',None))
    assert len(families)==len({k for k,_,_ in families}) and {k for k,_,_ in families}==witnesses.keys()
    models = []
    for key,family,word in families:
        record = dict(type=key, construction=family, **witnesses[key])
        if word is not None:
            record['opening_bracelet']=word
        models.append(record)
    return dict(pass_name='20',follows='B',seed=[20]*20,scope='outside four standard families',
                ordinary=[3,4,5,6,8,10,12,16,20],mixed=[[3,3,6,6],[3,6,3,6]],
                closed_types=len(models),constructions=dict(Counter(r['construction'] for r in models)),
                angular_census='parquet-c20-belts.json',cap_certificates='parquet-c20-direct-caps.json',
                types=models)


if __name__=='__main__':
    report = catalogue()
    save(OUT/'parquet-pass-20.json',report)
    print(report['closed_types'],report['constructions'])
