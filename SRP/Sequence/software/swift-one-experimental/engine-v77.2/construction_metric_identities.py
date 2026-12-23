"""Exact distance identities imposed by explicit construction expressions.

Prescribed distances alone are NOT identities of a parameterized expression.
This ledger records only distances forced by the construction on its entire
smooth domain. Its purpose is to authorize algebraic derivative rewrites.
"""
from fractions import Fraction
from itertools import combinations
import structural as S


UNIT=(1,1)
def pair(a,b):return tuple(sorted((a,b)))


class MetricIdentities:
    def __init__(self,model):
        self.model=model
        self.before=[]
        self.actions=[]
        self.required={}
        for face in model.faces:
            for i,a in enumerate(face):
                for j,b in enumerate(face):
                    if i<j:self.required.setdefault(pair(a,b),set()).add(S.chord(len(face),j-i))
        fixed=model.faces[model.base]
        known=set(fixed)
        ledger={pair(a,b):S.chord(len(fixed),j-i)
                for i,a in enumerate(fixed)for j,b in enumerate(fixed)if i<j}
        for parameter in model.selected['parameters']:
            target=parameter['vertex']
            for anchor,key in zip(parameter['anchors'],parameter['squared_radii']):ledger[pair(target,anchor)]=tuple(key)
            known.add(target)
        for step in model.steps:
            self.before.append(dict(ledger))
            imposed={};reason='no unconditional new distance identity'
            kind=step['kind'];unit_frame=False
            if kind=='panel':
                face=model.faces[step['face']];anchors=step['anchors']
                def chord(a,b):return S.chord(len(face),abs(face.index(a)-face.index(b)))
                if all(self.equal(ledger.get(pair(a,b)),chord(a,b))for a,b in combinations(anchors,2)):
                    # Existing non-anchor vertices are retained by the actual
                    # evaluator, so they cannot silently acquire identities.
                    generated=set(anchors)|(set(face)-known)
                    imposed={pair(a,b):chord(a,b)for a,b in combinations(generated,2)}
                    reason='affine panel with three congruent anchors'
                known.update(face)
            elif kind=='proper_star':
                v=step['center'];target=step['vertex'];other=step['other'];a,b=step['sum_anchors']
                rays_unit=all(self.equal(ledger.get(pair(v,w)),UNIT)for w in(other,a,b))
                ka,kb=ledger.get(pair(other,a)),ledger.get(pair(other,b))
                va,vb=S.exact_chord(ka),S.exact_chord(kb)
                numerator=tuple(Fraction(x)for x in step['numerator'])
                # 2(a+b)=4-|other-a|^2-|other-b|^2.
                compatible=va is not None and vb is not None and S.sub(S.sub((Fraction(4),Fraction(0)),va),vb)==numerator
                if rays_unit and compatible:
                    imposed={pair(v,target):UNIT,pair(target,a):kb,pair(target,b):ka}
                    reason='three unit rays and imposed star dot sums'
                known.add(target)
            elif kind=='sphere':
                unit_frame=step.get('frame')=='unit_center_pair'and all(self.equal(ledger.get(pair(step['center'],v)),UNIT)for v in step['other_anchors'])
                if step.get('frame')!='unit_center_pair' or unit_frame:
                    imposed={pair(step['vertex'],v):tuple(key)for v,key in zip(step['anchors'],step['squared_radii'])}
                    reason='three sphere distances imposed by analytic formula'
                known.add(step['vertex'])
            elif kind=='multisphere':
                # A linear sphere-difference solve imposes differences of
                # squared distances, not the original individual distances.
                known.add(step['vertex'])
                reason='linear differences do not impose individual radii'
            ledger.update(imposed)
            self.actions.append(dict(kind=kind,unit_center_identity=unit_frame,
                                     proper_star_identity=kind=='proper_star'and bool(imposed),
                                     reason=reason,imposed=imposed))
        self.final=ledger

    @staticmethod
    def equal(first,second):
        if first is None or second is None:return False
        if first==second:return True
        a,b=S.exact_chord(first),S.exact_chord(second)
        return a is not None and b is not None and a==b

    def unit_center_identity(self,stage):
        return self.actions[stage]['unit_center_identity']

    def proper_star_identity(self,stage):
        return self.actions[stage]['proper_star_identity']

    def original_pair_imposed(self,edge):
        return edge in self.final and all(self.equal(self.final[edge],key)for key in self.required[edge])
