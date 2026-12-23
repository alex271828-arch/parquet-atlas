"""Finite transfer around a proper spherical four-bar with alternating sector angles."""
from compiler import FoldConstruction, edge
from hashlib import sha256
import json


def alternating(sizes):
    return (len(sizes)==4 and sizes[:2]==sizes[2:] and
            2*(sizes[0]+sizes[1]) != sizes[0]*sizes[1])


class ProperConstruction(FoldConstruction):
    def contact_step(self,v,given):
        star=self.stars[v]
        if not alternating([len(self.faces[j]) for _,_,j in star]):
            raise ValueError('Unverified four-bar transfer')
        pair=next((i for i in range(4) if {star[i][2],star[(i+1)%4][2]}==set(given)),None)
        if pair is None or any(not set(self.faces[j])<=self.pos.keys() for j in given):
            raise ValueError('Transfer requires two placed consecutive faces')
        a,b,c,d=[star[(pair+i)%4][0] for i in range(4)]
        origin=self.pos[v]
        A,B,C=(self.minus(self.pos[w],origin) for w in (a,b,c))
        axis=self.plus(A,C)
        g=self.dot(axis,axis)
        self.c.positive(g)
        q=self.div(self.mul(self.c.two,self.dot(axis,B)),g)
        target=self.plus(origin,self.minus(self.scale(q,axis),B))
        if d in self.pos:
            for actual,required in zip(self.pos[d],target):
                self.c.eq(actual,required)
        else:
            self.pos[d]=target
            self.construction.update(edge(d,w) for w in (v,a,c))
        for prev,next_,j in star:
            before=set(self.pos)
            if set(self.faces[j])-before:
                self.affine_panel(j,[v,prev,next_])
                self.mark_new_chords(j,before,[v,prev,next_])


def compile_metric(faces,schedule):
    system=ProperConstruction(faces,schedule)
    system.run()
    closures=system.closures()
    return dict(schema='srp-proper-fold-circuit-v1',faces_sha256=sha256(
                json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                labels=system.labels,positions=[system.pos[i] for i in range(len(system.labels))],
                nodes=system.c.nodes,assertions=list(dict.fromkeys(system.c.assertions)),
                heights=system.lift_inputs,seed_edges=system.seed_edges,corner_constants=system.corner_constants,
                closures=closures,gauge=dict(face=schedule['face'],fixed_face_normal=[0,0,1]))
