"""Shared unsigned flanking-ray products, certified Gram relations, and affine rows."""

import ctypes
import fcntl
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile

from emptiness_support.belts import map_stars
from emptiness_support.star_model import model
from standard_support import local_gram as gram
from standard_support.folds import FoldCover

HERE = Path(__file__).resolve().parent
GRIDS = (128, 256, 512)
BUDGETS = (128, 512, 1024)
WORD_MASK = (1 << 64) - 1
FORMAT = 'shared-star-network-v1'


def _digest(item):
    return hashlib.sha256(json.dumps(item, separators=(',', ':')).encode()).hexdigest()


@lru_cache(maxsize=3)
def native(bins):
    if bins not in GRIDS:
        raise ValueError('unsupported star-network resolution')
    compiler = shutil.which(os.environ.get('CXX', 'c++'))
    if not compiler:
        raise FileNotFoundError('The shared star network requires a C++17 compiler')
    flags = ('-O3', '-std=c++17', '-dynamiclib' if platform.system() == 'Darwin' else '-shared', '-fPIC', '-DNBIN='+str(bins))
    key = hashlib.sha256(repr((compiler, flags, platform.system(), platform.machine())).encode())
    for file in ('network.cpp', 'relations.hpp'):
        key.update((HERE/file).read_bytes())
    cache = Path(os.environ.get('XDG_CACHE_HOME', Path.home()/'.cache'))/'srp-filter-2.1'
    cache.mkdir(parents=True, exist_ok=True)
    binary = cache/('unsigned-'+key.hexdigest()[:28]+'.so')
    if not binary.exists():
        with binary.with_suffix('.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not binary.exists():
                with tempfile.TemporaryDirectory(dir=cache) as d:
                    target = Path(d)/'network.so'
                    subprocess.run((compiler,*flags,str(HERE/'network.cpp'),'-o',str(target)),check=True)
                    os.replace(target,binary)
    fn = ctypes.CDLL(str(binary)).network_search
    out = ctypes.POINTER(ctypes.c_int)
    fn.argtypes = (ctypes.c_char_p, ctypes.c_int, out, out)
    fn.restype = ctypes.c_int
    return fn


def edge_variables(faces):
    """Return the unsigned variable at each unordered map edge."""
    return model(map_stars(faces),edge_variables=True)[0]


def _expand(mask, bins):
    if bins == 128:
        # A coarse pin can own an exact cell endpoint on just one side.
        # Expand the masks by a cell to preserve closed boundaries.
        return (mask | mask << 1 | mask >> 1) & ((1<<bins)-1)
    stride = bins//128
    block = (1<<stride)-1
    expanded = 0
    while mask:
        bit = mask & -mask
        expanded |= block << ((bit.bit_length()-1)*stride)
        mask -= bit
    return (expanded | expanded<<1 | expanded>>1) & ((1<<bins)-1)


def _affine(rows, nv):
    out=[]
    for lo,hi,terms in rows:
        if len(terms)>8:
            continue
        numbers=[int(lo),int(hi)]
        for v,l,h in terms:
            if not 0<=v<nv or l>h:
                raise ValueError('invalid affine row variable or bounds')
            numbers.extend((int(v),int(l),int(h)))
        if lo>hi:
            raise ValueError('invalid affine constant bounds')
        if max(map(abs,numbers)) >= 1<<62:
            continue
        out.append((len(terms),*numbers))
    return out


def check(faces, *, affine=None, grids=GRIDS, budgets=BUDGETS, pins=()):
    """Test a finite outer cover. All discharged alternatives are necessary.

    Affine rows are (constant_lo, constant_hi, [(var, lo, hi), ...]), all
    coefficients in one integer scale per row. The default derives the chord
    equations directly from the faces, adding elimination from grid 256 on. Pins are (variable, 128-bin
    mask) or {'edge':[u,v], 'mask':int, 'bins':128} from a verified panel cover.
    """
    return _run(map_stars(faces),faces,affine,grids,budgets,pins)


def check_fragment(stars, *, grids=(128,256), budgets=(128,512)):
    """Test a collection of full cyclic stars; every unglued port has a fresh label.

    The absences of adjoining faces or neighbors outside the fragment impose
    no condition. Vertex labels and both cyclic lists may be any integers
    valid for the map model; sector sizes must be regular polygon sizes 3–11.
    """
    return _run(stars,None,(),grids,budgets,())


def _run(stars,faces,affine,grids,budgets,pins):
    if not stars:
        raise ValueError('an empty star collection has no constraints')
    for v,(rays,word) in stars.items():
        if (len(rays)!=len(word) or len(set(rays))!=len(rays) or v in rays or
            not 3<=len(rays)<=5 or any(not 3<=s<=11 for s in word)):
            raise ValueError('invalid cyclic regular-face star')
    variables,pairs,triples,fixed = model(stars,edge_variables=True)
    nv=1+max(variables.values())
    if len(grids)!=len(budgets) or not grids:
        raise ValueError('a positive budget is required for every grid')
    if any(n not in GRIDS for n in grids) or any(type(b) is not int or not 1<=b<1<<30 for b in budgets):
        raise ValueError('invalid grid or budget')
    keys={}
    rules=[]
    for *vs,word in pairs+triples:
        rules.append((keys.setdefault(tuple(word),len(keys)),*vs))
    normalized=[]
    for row in pins:
        if isinstance(row,dict):
            if row['bins']!=128:
                raise ValueError('panel pins must use the 128-bin grid')
            v,mask=variables[tuple(sorted(row['edge']))],int(row['mask'])
        else:
            v,mask=row
        if not 0<=v<nv or not 0<=mask<1<<128:
            raise ValueError('invalid panel pin')
        normalized.append((v,mask))
    from .affine import equations as derive_equations
    provided=None if affine is None else list(affine)
    by_mode={}
    table_lines=[]
    for word in keys:
        args=[]
        for n in word:
            args.extend((n,*gram.cosine(n)))
        if len(word)==3:
            args.extend((0,0,0))
        table_lines.append(' '.join(map(str,args)))
    rule_lines=[' '.join(map(str,row)) for row in rules]
    report=dict(excluded=False,reason='star_network_undecided',variables=nv,
                binary_rules=len(pairs),ternary_rules=len(triples),pin_count=len(normalized),
                attempts=[])
    for bins,budget in zip(grids,budgets):
        eliminate=bins>=256 and provided is None
        if eliminate not in by_mode:
            rows=derive_equations(faces,variables,eliminate=eliminate) if provided is None else provided
            equations=_affine(rows,nv)
            lines=[' '.join(map(str,row)) for row in equations]
            by_mode[eliminate]=lines,len(rows)-len(equations)
        eq_lines,dropped=by_mode[eliminate]
        domains={}
        cover=FoldCover(bins)
        def pin(v,mask):
            domains[v]=domains.get(v,cover.full_mask)&mask
        for v,n in fixed:
            pin(v,cover.cells(gram.cosine(n)))
        for v,mask in normalized:
            pin(v,_expand(mask,bins))
        pin_lines=[]
        for v,mask in sorted(domains.items()):
            pin_lines.append(' '.join(map(str,(v,*((mask>>i)&WORD_MASK for i in range(0,bins,64))))))
        modes=(('affine',eq_lines),('stars',[])) if eq_lines else (('stars',[]),)
        for mode,active in modes:
            header=f'{len(keys)} {nv} {len(rules)} {len(domains)} {len(active)}'
            stream='\n'.join((header,*table_lines,*rule_lines,*pin_lines,*active)).encode()
            nodes,limited=ctypes.c_int(),ctypes.c_int()
            decision=native(bins)(stream,budget,ctypes.byref(nodes),ctypes.byref(limited))
            if decision not in (0,1):
                raise RuntimeError('could not evaluate the certified shared star network')
            attempt=dict(bins=bins,budget=budget,mode=mode,nodes=nodes.value,
                         affine_rows=len(active),omitted_affine_rows=dropped if mode=='affine' else 0,
                         outcome='exhausted' if decision else ('node_limit' if limited.value else 'compatible_bins'))
            report['attempts'].append(attempt)
            if decision:
                report.update(excluded=True,reason='inconsistent_shared_star_network',certificate=dict(
                    format=FORMAT,instance_sha256=hashlib.sha256(stream).hexdigest(),
                    **attempt))
                if faces is None:
                    encoded=[[v,list(r),list(w)] for v,(r,w) in stars.items()]
                    report['certificate']['fragment_sha256']=_digest(encoded)
                else:
                    report['certificate']['faces_sha256']=_digest(faces)
                return report
    return report


def replay(faces, certificate, *, affine=None, pins=()):
    """Reconstruct the supplying grid and check the entire regenerated certificate."""
    if certificate.get('format')!=FORMAT or certificate.get('faces_sha256')!=_digest(faces):
        return False
    grid,budget=certificate['bins'],certificate['budget']
    if certificate['mode']=='stars':
        affine=()
    outcome=check(faces,affine=affine,pins=pins,grids=(grid,),budgets=(budget,))
    return outcome.get('certificate')==certificate


def replay_fragment(stars,certificate):
    """Recheck a partial collection of complete stars at its reported resolution."""
    if certificate.get('format')!=FORMAT or 'fragment_sha256' not in certificate:
        return False
    result=check_fragment(stars,grids=(certificate['bins'],),budgets=(certificate['budget'],))
    return result.get('certificate')==certificate
