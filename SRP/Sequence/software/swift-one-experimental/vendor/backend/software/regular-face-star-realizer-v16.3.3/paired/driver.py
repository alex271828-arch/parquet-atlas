"""The v15 paired-fold route over both relative signs of its two seed angles."""
import csv
import json
import os
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from time import monotonic

from .cover.geometry import validate
from .cover.search import read, write, filehash
from .refine import distinct

HERE=Path(__file__).resolve().parent


def run(faces,selection,out,*,depth=None,seconds=0,pairs_only=False):
    began=monotonic()
    out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    validate(faces,selection)
    selected=out/'selection.json'
    if selected.exists() and read(selected)!=selection:
        raise ValueError('Changed paired fragment in this run')
    write(selected,selection)
    def left():
        return max(.001,seconds-(monotonic()-began)) if seconds else 0

    def sector(sign):
        name='same' if sign==1 else 'opposite'
        destination=out/name
        destination.mkdir(exist_ok=True)
        q=dict(faces=faces,selection=selection,out=str(destination),depth=depth,seconds=left())
        child=subprocess.run([sys.executable,'-B',str(HERE/'worker.py')],input=json.dumps(q),
                             stdout=subprocess.PIPE,text=True,check=True,
                             env=dict(os.environ,SRP_PAIRED_CHART_SIGN=str(sign)))
        path=Path(json.loads(child.stdout))
        if not path.resolve().is_relative_to(destination):raise ValueError('Unexpected cover path')
        c=read(path)
        if c['second_fold_sign']!=sign or c['seed_edges']!=selection['seed_edges']:
            raise ValueError('Mismatched fold orientation or seed')
        return path,c

    with ThreadPoolExecutor(max_workers=2) as pool:
        charts=list(pool.map(sector,(1,-1)))
    roots=[]
    for _,c in charts:
        for root in c['roots']:
            record=dict(root,second_fold_sign=c['second_fold_sign'])
            if c['second_fold_sign']==-1:
                (l,h),(a,b)=root['intervals']
                record['intervals']=[[l,h],[str(-Fraction(b)),str(-Fraction(a))]]
            roots.append(record)
    unresolved=sum(c['unresolved_source_cells'] for _,c in charts)
    complete=all(c['global_search_complete'] for _,c in charts) and distinct(roots)
    receipt=dict(schema='two-signed-paired-contact-charts-v16',faces_sha256=charts[0][1]['faces_sha256'],
                 seed_edges=selection['seed_edges'],unresolved_source_cells=unresolved,root_count=len(roots),
                 global_search_complete=complete,roots=roots,seconds=monotonic()-began,
                 charts=[dict(path=str(p.relative_to(out)),sha256=filehash(p),sign=c['second_fold_sign'],
                              roots=c['root_count'],pending=c['unresolved_source_cells']) for p,c in charts])
    proof=out/'cover.json'
    if proof.exists():
        previous=read(proof)
        # Extension checkpoints bind the bytes of the cover. Reopening the
        # same signed cover must not alter its hash just to report a new time.
        receipt['seconds']=previous['seconds'] if (
            dict(previous,seconds=0)==dict(receipt,seconds=0)) else receipt['seconds']
    write(proof,receipt)
    with (out/'fold-pairs.tsv').open('w',newline='') as file:
        table=csv.writer(file,delimiter='\t')
        table.writerow(('index','u_lower','u_upper','v_lower','v_upper','sign_word','second_angle_sign'))
        for k,rec in enumerate(roots,1):
            table.writerow((k,*rec['intervals'][0],*rec['intervals'][1],rec['word'],rec['second_fold_sign']))
    details=dict(fold_pair_count=len(roots),patch_search_complete=complete,fold_cover_file=str(proof),
                 fold_pairs_file=str(out/'fold-pairs.tsv'),cover_seconds=receipt['seconds'])
    if not complete:
        status,reason='open','signed fold cover has unresolved cells or root intervals'
    elif pairs_only:
        status,reason='pairs_exhausted','all relevant signed fold pairs were isolated'
    else:
        from .extension import extend
        result=extend(faces,proof,out/'extension',seconds=left())
        status,reason=result['status'],result['reason']
        if 'continuation' in result:details['continuation']=result['continuation']
        details['extension_seconds']=result['seconds'];details['extension_file']=str(out/'extension/result.json')
    items=read(out/'extension/realizations.json')['realizations'] if 'extension_file' in details else []
    done=status in ('absent','enumerated')
    listing=out/'realizations.json';write(listing,dict(count_is_complete=done,realizations=items))
    result=dict(status=status,reason=reason,accepted_count=len(items) if items or done else None,
                global_search_complete=done,classification_status='provisional',independent_certificate_replay=False,
                realizations_file=str(listing),faces_sha256=receipt['faces_sha256'],wall_seconds=monotonic()-began,
                **details)
    evidence=[selected,proof,out/'fold-pairs.tsv',listing]
    if 'extension_file' in details:evidence.append(Path(details['extension_file']))
    result['evidence_sha256']={str(p.relative_to(out)):filehash(p) for p in evidence}
    write(out/'result.json',result)
    return result,items
