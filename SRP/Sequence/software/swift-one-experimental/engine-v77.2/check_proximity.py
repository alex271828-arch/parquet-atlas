"""Targeted persistent-constraint, geometric and branch-isolation checks."""
from fractions import Fraction as Q
from itertools import combinations
from time import monotonic
import json,unittest
from flint import arb,ctx
import precompile_affine as AF
import precompile_proximity as P


def interval(lo,hi):return arb(str(lo)).union(arb(str(hi)))
def data_for_triangles(count):
    faces=[list(range(3*k,3*k+3))for k in range(count)]
    radii=[[list(pair),[['1','1']]]for face in faces for pair in combinations(face,2)]
    return dict(faces=faces,radii=radii,steps=[],auxiliary_panels=[])


def point(space,x,y=0,z=0):
    return tuple(value if isinstance(value,AF.Affine)else space.constant(value)for value in(x,y,z))


def advance(points,state,config,space,**kwargs):
    return P.advance(points,state,config,{},None,space,monotonic()+30,**kwargs)


class PersistentProximityChecks(unittest.TestCase):
    def setUp(self):self.precision=ctx.prec;ctx.prec=192
    def tearDown(self):ctx.prec=self.precision

    def start(self,count=2):
        config=P.prepare(data_for_triangles(count));space=AF.Space(2)
        t=space.parameter(interval(-1,1),0)
        points={0:point(space,t),3:point(space,t+arb(1)/200)}
        points,state,bad,stats=advance(points,None,config,space)
        self.assertIsNone(bad);self.assertTrue(state.active)
        self.assertIn((0,3),state.near_pairs)
        return config,space,t,points,state

    def test_actual_inherited_fact_rejects_after_coordinate_correlation_is_forgotten(self):
        config,space,t,points,state=self.start()
        broad=space.parameter(interval('-0.995','1.005'),1)
        forgotten={0:point(space,t),3:point(space,broad),4:point(space,t+2)}
        _,fresh,fresh_bad,_=advance(forgotten,None,config,space)
        self.assertIsNone(fresh_bad);self.assertFalse(fresh.active)
        _,successor,bad,_=advance(forgotten,state,config,space)
        self.assertIsNotNone(bad)
        self.assertIn('persistent',bad['reason'])
        self.assertGreater(successor.revision,state.revision)

    def test_recursive_near_bound_spreads_across_reboxed_middle_vertex(self):
        config,space,t,points,state=self.start(3)
        broad=space.parameter(interval('-0.995','1.005'),1)
        extended={0:point(space,t),3:point(space,broad),6:point(space,broad+arb(1)/250)}
        _,next_state,bad,stats=advance(extended,state,config,space)
        self.assertIsNone(bad)
        self.assertIn((0,6),next_state.near_pairs)
        self.assertLess(next_state.distance2_upper(0,6),Q(1,10000))
        self.assertGreater(stats['distance_updates'],0)

    def test_sibling_states_are_isolated_and_original_state_is_immutable(self):
        config,space,t,points,state=self.start();before=state.summary(True,True)
        broad=space.parameter(interval('-0.995','1.005'),1)
        impossible={0:point(space,t),3:point(space,broad),4:point(space,t+2)}
        possible={0:point(space,t),3:point(space,broad),4:point(space,t+arb(201)/200)}
        _,bad_child,bad,_=advance(impossible,state,config,space)
        _,good_child,good_bad,_=advance(possible,state,config,space)
        self.assertIsNotNone(bad);self.assertIsNone(good_bad)
        self.assertEqual(before,state.summary(True,True))
        self.assertIsNot(bad_child.distances,good_child.distances)
        with self.assertRaises(TypeError):state.distances[(0,3)]=None
        json.dumps(good_child.summary(True,True))

    def test_pending_work_is_retained_and_resumed(self):
        config=P.prepare(data_for_triangles(2));space=AF.Space(1)
        t=space.parameter(interval(-1,1));points={0:point(space,t),3:point(space,t+arb(1)/200)}
        points,state,bad,stats=advance(points,None,config,space,max_work=0)
        self.assertIsNone(bad);self.assertTrue(state.active);self.assertGreater(len(state.pending),0)
        points,done,bad,stats=advance(points,state,config,space,max_work=100000)
        self.assertIsNone(bad);self.assertFalse(done.pending)
        self.assertIn((0,3),done.near_pairs)

    def test_positive_hinged_unit_triangles_are_retained(self):
        faces=[[0,1,2],[0,1,3]]
        radii=[[list(pair),[['1','1']]]for pair in sorted(set(pair for face in faces for pair in combinations(face,2)))]
        config=P.prepare(dict(faces=faces,radii=radii,steps=[],auxiliary_panels=[]))
        space=AF.Space(1);height=arb(3).sqrt()/2;angle=arb(1)/100
        points={0:point(space,0),1:point(space,1),2:point(space,arb(1)/2,height),
                3:point(space,arb(1)/2,height*angle.cos(),height*angle.sin())}
        _,state,bad,_=advance(points,None,config,space)
        self.assertIsNone(bad);self.assertTrue(state.active);self.assertIn((2,3),state.near_pairs)

    def test_overlapping_boxes_do_not_activate_proximity(self):
        config=P.prepare(data_for_triangles(2));space=AF.Space(2)
        a=space.parameter(interval(-1,1),0);b=space.parameter(interval(-1,1),1)
        _,state,bad,_=advance({0:point(space,a),3:point(space,b)},None,config,space)
        self.assertIsNone(bad);self.assertFalse(state.active)

    def test_original_panel_identity_contracts_reboxed_pair_vectors(self):
        square=[0,1,2,3];triangle=[4,5,6]
        rows=[]
        for i,j in combinations(range(4),2):
            radius2=2 if j-i==2 else 1
            rows.append([[square[i],square[j]],[[str(radius2),str(radius2)]]])
        rows.extend([[list(pair),[['1','1']]]for pair in combinations(triangle,2)])
        config=P.prepare(dict(faces=[square,triangle],radii=rows,auxiliary_panels=[],
            steps=[dict(kind='panel',face=0,anchors=[0,1,3],
                        affine=[[2,[['1','1'],['1','1']]]])]))
        space=AF.Space(1);t=space.parameter(interval(-1,1))
        points={0:point(space,t),1:point(space,t+1),3:point(space,t,1),
                4:point(space,t+arb(1)/200)}
        points,state,bad,_=advance(points,None,config,space)
        self.assertIsNone(bad);self.assertTrue(state.active)
        points[2]=point(space,space.constant(interval(-3,4)),
                        space.constant(interval(-3,4)),space.constant(interval(-3,4)))
        contracted,successor,bad,stats=advance(points,state,config,space)
        self.assertIsNone(bad);self.assertGreater(stats['relation_checks'],0)
        relative=successor.vectors[(0,2)].box
        for (lo,hi),expected in zip(relative,(-P.SCALE,-P.SCALE,0)):
            self.assertLessEqual(lo,expected);self.assertGreaterEqual(hi,expected)
            self.assertLess(hi-lo,100)
        self.assertLess(float(contracted[2][1].range.rad()),1e-8)
        self.assertLess(float(contracted[2][2].range.rad()),1e-8)
        self.assertTrue(any(proof.rule=='original panel identity on pair-vectors'
                            for proof in successor.proofs))


if __name__=='__main__':unittest.main(verbosity=2)
