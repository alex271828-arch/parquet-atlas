"""Compile nonincident edge–face tests as soon as a contact reconstruction places their vertices."""
import ctypes
from pathlib import Path
import numpy as np


def build(out,faces,model,compiler):
    lib,key=compiler(out,Path(__file__).with_suffix('.cpp'))
    ptr=ctypes.c_void_p
    lib.embedding_begin.argtypes=[];lib.embedding_begin.restype=None
    lib.embedding_panel.argtypes=[ctypes.c_int,ptr,ctypes.c_int,ptr,ctypes.c_int]
    lib.embedding_panel.restype=None
    lib.embedding_rows.argtypes=[ctypes.c_int,ctypes.c_int,ptr];lib.embedding_rows.restype=None
    # Positions 0–9 use only the two hinges. Positions 10–14 need the three shared sphere signs.
    keys=('o','e','f','a','b','x','y','d','z','p','q','hub','r','contact2','tip')
    position={model['roles'][k]:i for i,k in enumerate(keys)}
    if len(position)!=len(keys):raise ValueError('Contact vertex roles overlap')
    edges={tuple(sorted((a,b))) for face in faces for a,b in zip(face,face[1:]+face[:1])}
    lib.embedding_begin()
    for f in faces:
        if any(v not in position for v in f):continue
        face=np.array([position[v] for v in f],dtype=np.int32)
        groups=[[],[]]
        for a,b in sorted(edges):
            if a in f or b in f or a not in position or b not in position:continue
            hi=max(int(face.max()),position[a],position[b])
            groups[int(hi>=10)].append([position[a],position[b]])
        for stage,pairs in enumerate(groups):
            if pairs:
                array=np.ascontiguousarray(pairs,dtype=np.int32)
                lib.embedding_panel(stage,face.ctypes.data,len(face),array.ctypes.data,len(pairs))
    return lib.embedding_rows,key
