"""The training subset may select a permutation, never a deletion."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import standard
import tuning
from test_standard import prism, coplanar, truncated_cube
from test_deeper import TETRA


class OrderTests(unittest.TestCase):
    def test_marginal_benefit(self):
        names=['gram','bins256','linear','rank','stars']
        def cost(a,b,c):
            return dict(zip(names,[(1,False),(2,False),(30,a),(1,b),(8,c)]))
        sample=[(i,str(i),cost(*bits)) for i,bits in enumerate([
            (True,True,False),(True,True,True),(False,False,True),(False,False,False)])]
        selected=tuning.order(sample,names)
        self.assertEqual(selected,['gram','bins256','rank','stars','linear'])
        self.assertEqual(tuning.score(sample,selected)['retained'],1)
        self.assertEqual(tuning.order([(0,'id',{'gram':(2,True)})],names),names)

    def test_full_order_and_positive_controls(self):
        names=[name for name,_ in standard.STAGES]
        with self.assertRaises(ValueError):
            standard.evaluate(TETRA,order=names[:-1])
        with self.assertRaises(ValueError):
            standard.evaluate(TETRA,order=names[:-1]+['gram'])
        for faces in [TETRA,coplanar()]+[prism(n) for n in range(4,12)]:
            self.assertFalse(standard.evaluate(faces,order=names[:2]+names[2:][::-1])['excluded'])
        self.assertTrue(standard.evaluate(truncated_cube(),order=names)['excluded'])


if __name__=='__main__':
    unittest.main()
