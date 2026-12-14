"""Supply the recorded residual terminals ONLY in the separate inverse benchmark."""
from saturate import ROOT,BASE,rows,tag,inventory,as_jsonl,check
from propagation import inspect


def run():
    folder=ROOT/'benchmark'
    folder.mkdir(exist_ok=True)
    src=[]
    for r in rows(BASE/'reductions/roots.jsonl'):
        f=r['faces']
        name,d,_,_,_=inventory(f)
        if name=='residual' and 3<=d<=8:
            check(inspect(f)['terminal'] and r['catalogue_id'])
            src.append(dict(source='recorded terminal control',d=d,faces=f))
    check(len({tag(r['faces']) for r in src})==len(src))
    (folder/'archive-controls.jsonl').write_text(as_jsonl(src))
    print('controls',len(src))




def fixed():
    """No pentagon may disappear. Choose controls by the independently coded support test."""
    from reduce_maps import reductions
    q=BASE/'reductions'
    fixed={r['child'] for r in rows(q/'elementary-steps.jsonl') if r['added_P']==0}
    src=[]
    for r in rows(q/'elementary-maps.jsonl'):
        f=r['faces']
        name,d,p,_,_=inventory(f)
        if name!='residual' or d==9:continue
        if r['code'] in fixed:continue
        check(not any(inventory(parent)[2]==p for _,parent,_ in reductions(f)))
        src.append(dict(source='recorded pentagon-preserving control',d=d,faces=f))
    check(len({tag(r['faces']) for r in src})==len(src))
    (ROOT/'benchmark/archive-fixed.jsonl').write_text(as_jsonl(src))
    print('fixed controls',len(src))


if __name__=='__main__':
    run()
    fixed()
