"""Continuous octagon folds. All rim operations use the enlarged B alphabet."""
from collections import Counter
from fractions import Fraction
from itertools import product

from flint import arb
from parquet_belt_symmetry import belt_symmetries
from parquet_c10_dimer_cycle import verify_partition
from parquet_c16_direct_caps import bracelets
from parquet_c8_dimer_square import pin
from parquet_c8_dimer_square_pin import isolant
from parquet_c8_quad_exceptional import root_hinges
from parquet_c8_triple_closures import symmetric_fold
from parquet_c8_triple_exceptional import root_interval
from parquet_gj_angle_checks import c,s
from parquet_hp_outer import ball, spokes
from parquet_hp_window import transfer
from parquet_layer_belts import layer_word_domains
from parquet_layer_links import fold_id
from parquet_octagon_layers import linked_assignments, orbit
from parquet_sixty_44444_intervals import transfer as interval_transfer
from parquet_z_4444_continuous_cover import rim_pass
import parquet_c8_quad_dimer as d
import parquet_c8_quad_opposite as opposite
import parquet_c8_quad_tzt as tzt
import parquet_c8_quad_fixed_windows as fw
import parquet_c8_quad_certificate as ce
import parquet_c8_dimer_upper as up
import parquet_c8_triple as tri

T, R, Z = (3,)*3, (4,)*4, (3,3,6,6)


def finite(quad, tests, rim, extend):
    """Check all M rings and the two pins with a trapezoidal corner in D^4."""
    M, D = quad.M, quad.D
    rows = []
    pins = quad.m_pins()
    groups = quad.belt_rings()
    assert ((T,)*8) in groups and (D,D[::-1])*4 in groups
    assert sum(M in ring for ring in groups)==7
    cases = [(r,quad.edge_folds(r,r.index(M),x)) for r in groups if M in r for x in pins]
    for g in root_hinges().values():
        y = (s(3)**2*g+c(3)**2)/s(8)
        x = transfer(8,D[::-1],y)
        r = (D,D[::-1])*4
        xs = quad.edge_folds(r,0,x)
        assert xs == (y,x)*4
        cases.append((r,xs))
    for r,xs in cases:
        if xs is None:
            continue
        sf = tuple(quad.spokes(f,xs[i-1],xs[i]) for i,f in enumerate(r))
        domains = layer_word_domains(r,quad.CAT)
        # Only 3,3 can occur at the seed and the adjacent rectangle in D^4.
        if M not in r:
            edges, corners = domains
            corners = [tuple(w for w in ws if w[1 if r[i][0]==4 else -1]==3)
                       for i,ws in enumerate(corners)]
            domains = edges, corners
        ls = linked_assignments(r,*domains,sf,quad.fits)
        if M not in r:
            group = belt_symmetries(quad.SEED,r)
            ls = sorted({min(orbit((e,b),group)) for e,b in ls if any(6 in w for w in b)})
        else:
            ls = list(ls)
        check = tests(tuple(ball(x) for pair in sf for x in pair))
        valid = [v for v in ls if rim_pass(rim(*v),check,True)]
        row = dict(kind='M' if M in r else 'D',layers=len(ls),rim=len(valid))
        if valid:
            st, models, free = extend(r,tuple(map(fold_id,xs)),valid)
            assert not models and not free
            row['nodes'] = st['nodes']
        rows.append(row)
    print('M and D exceptional', [r for r in rows if r['layers']], flush=True)
    return rows


def uniform(tests, rim, extend):
    """Rebuild the elimination polynomials and check every isolated root."""
    table = tri.isolate()
    survived = 0
    for row in table['local']:
        u,box = root_interval(row)
        x = (ball((1-c(8))/2)-u)/ball(s(8)*s(3))
        y = interval_transfer(8,T,(x,(1-x*x).sqrt()))[0]
        xs = (x,y)*4
        hs = sum((spokes(8,T,xs[i-1],xs[i]) for i in range(8)),())
        check = tests(hs)
        if not any(row['far']):
            ls = [(e,(T,)*8) for e in product([T,Z],repeat=8)]
        else:
            # No triangular corner panel. Every corner panel must contribute
            # a 6 next to a panel of one parity. Only a Z can take two of them.
            assert not row['pairs'] and sum(map(bool,row['far']))==1
            far, = [side for side in row['far'] if side]
            assert all(a!=b for _,a,b,_ in far)
            if not any(k=='Z' for k,_,_,_ in far):
                continue
            # Either parity is cheap enough. Include both to make the
            # convention on the ascending hinges immaterial.
            ls = []
            for h in (0,1):
                opts = [[T,Z] if i%2!=h else [Z] for i in range(8)]
                b = tuple((3,3,6,6) if i%2==h else (3,6,6,3) for i in range(8))
                ls.extend((e,b) for e in product(*opts))
        valid = [v for v in ls if rim_pass(rim(*v),check,True)]
        if valid:
            x0 = symmetric_fold()
            u0 = (1-c(8))/2-s(8)*s(3)*x0
            # The approximate identifier in tri.isolate is only a hint.
            # The rational box contains a unique root of the polynomial.
            value = 0
            for coeff in reversed(row['poly']):
                value = value*u0+coeff
            assert value==0
            assert arb(box[0])/box[2] < ball(u0) < arb(box[1])/box[2]
            assert transfer(8,T,x0)==x0
            assert valid==[((T,)*8,(T,)*8)]
            st, models, free = extend((T,)*8,(fold_id(x0),)*8,valid)
            assert not free and all(all(sorted(w)!=[3,6,6,6,6] for _,w in f)
                                    for f in models.values())
            survived += 1
    assert survived==1
    return dict(polynomials=table['polynomials'], roots=table['physical_isolants'],
                local=len(table['local']), layers=survived, maps=len(models))


def fixed(i,label,extend):
    """Replay the derivative and exact value check without reading an archive."""
    n = ce.N
    (row,) = d.options(i,n,True)
    st,p,q,l,r = row
    assert st=='TTT' and p==q
    xx,yy = fw.cosine_pin(label)
    lo,hi = d.domain(d.D)
    t = (xx-lo)/(hi-lo)
    assert fw.REAL.lt(i,t*n) and fw.REAL.lt(t*n,i+1)
    if label==6:
        assert p.left_sector==p.right_sector==6
    else:
        assert (p.left_neighbor,p.left_sector,p.right_sector,p.right_neighbor)==(3,3,3,3)
        assert len(l)==len(r)==1 and l[0][0]==r[0][0]==8 and l[0][2]==r[0][2]=='one'
        x,y = [a.union(b) for a,b in zip(d.ends(Fraction(i,n)),d.ends(Fraction(i+1,n)))]
        h = (fw.sin(8)*y-fw.arb(1)/4)/(fw.arb(3)/4)
        assert not (1-2*(fw.arb(1)/4-3*h/4)**2).overlaps(fw.cos(3))
        assert not (fw.sin(8)*y-fw.arb(1)/2).contains(0)
        assert not fw.derivative(x,y).contains(0)
        assert fw.equation(xx,yy,c(8),s(8),s(3))==0
    stats, models, free = extend((d.D,d.D[::-1])*4, tuple(map(fold_id,(yy,xx)*4)),
                                 [((R,T)*4,(T,)*8)])
    assert not models and not free
    return stats['nodes']


def upper():
    """All possible flanks and all 66-rooted panels at the square pin."""
    for i in ce.CENTER:
        ce.station_modes(i)
    x,y,info = isolant()
    assert tuple(pin())==(x,y)
    assert d.ends(Fraction(min(ce.CENTER),ce.N))[0] < ball(x)
    assert ball(x) < d.ends(Fraction(max(ce.CENTER)+1,ce.N))[0]
    up.PATH.update(U=(3,6,6),V=(6,3,6),W=(6,6,3))
    assert {up.PATH[k] for k in 'HGUVW'}=={w[2:] for w in d.WORDS if w[:2]==(6,6)}
    ids,(local,edge,crown) = up.prepared()
    counts = Counter()
    for st in bracelets():
        for fl in product('TZ',repeat=8):
            for rg in product('HGUVW',repeat=4):
                rim = up.upper_rim(st,fl,rg,ids)
                counts['assignments'] += 1
                if any(local(a)[2]==() for a in rim):
                    continue
                counts['vertex'] += 1
                assert fl==('T',)*8 and rg==('G',)*4
                if any(not edge(a,rim[(i+1)%len(rim)]) for i,a in enumerate(rim)):
                    continue
                counts['edge'] += 1
                forced = [local(a)[2] for a in rim]
                assert all(len(rows)==1 and rows[0][4] for rows in forced)
                labels = tuple(rows[0][0] for rows in forced)
                assert labels in (R,(8,)*8)
    assert counts['edge']==2
    return dict(pin=info['fold'], **counts)


def check_all(quad, words, tests, rim, extend):
    assert d.WORDS==tzt.WORDS==opposite.WORDS==quad.WORDS==words
    assert set(d.ADJACENT)=={w[:2] for w in words}
    d.obligations = up.obligations = tests
    uniform_stats = uniform(tests,rim,extend)
    short = finite(quad,tests,rim,extend)
    leaves, rest = [], []
    for i in range(64):
        excluded, active = d.cover_job((i,64,ce.N))
        leaves.extend(excluded)
        rest.extend(active)
    verify_partition(leaves+rest)
    assert sorted(rest)==[(i,ce.N) for i in (9173,*ce.CENTER,31306)]
    return dict(uniform=uniform_stats, finite=short, excluded_boxes=len(leaves),
                windows=len(rest), fixed_nodes=[fixed(9173,5,extend),fixed(31306,6,extend)],
                upper=upper())
