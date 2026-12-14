"""Direct interval checks for tips.tex. Run with python3.10."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'contraction/further'))
from hh_check import H as K, quad, c, X, y, b, W, A, arb
from m_check import link
if not __debug__:
    raise ValueError('This check requires assertions')
for v in (arb('21.62'),42):
    for w in (32,42):
        assert W(v,w)>b and W(w,v)>b
for pair in [(31,32),(arb('24.34'),42),(14,42),(27,42),(31,38),(19,19)]:
    assert K(*pair)<-arb('0.5')
assert A(-b/(1+b))<arb('63.44')
E=lambda j:quad((108,60,60,108),j)
L=lambda j:quad((108,60,60,120),j)
assert E(26)[3]>arb('63.44') and E(26)[1]<42 and L(26)[1]<14
assert E(18)[1]>64 and L(18)[1]<27 and L(18)[2]<24
k=L(y)[1]
a,w,n=[A(v) for v in link(c(X),c(k))]
assert 59<a<60 and 65<w<66 and 18<n<19
print('All comparisons verified.')
