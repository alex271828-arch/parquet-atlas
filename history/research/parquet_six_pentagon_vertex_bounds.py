"""Necessary vertex counts for a new six-pentagon PP, using both rooted catalogues.

Each pentagonal corner shared by k pentagons accounts for 1/k of its vertex
and s/k of its residual defect. Enumerate the possible sums over all six
pentagons, matching the visible part of each marked pentagon to the same
rooted belt on all five corners. The four corners of a rooted trapezoid are
distinct. Its neighboring polygon slots are distinct facets: convex facets
intersect in a single vertex or side. External rim vertices need not be
distinct, so they are used only to constrain the observed fans.
"""
from collections import Counter
from functools import cache
import json
from pathlib import Path
from zipfile import ZipFile

from parquet_host_frontier import dependencies
from parquet_host_no_z import maximal_maps
from parquet_icosa_archive import ARCHIVE, source_maps
from parquet_host_saved_exceptions import pending_sources
from parquet_small_z_pentagon_frontier import orientations, partial_pentagons
from parquet_small_z_shared_stars import FACE
from parquet_small_z_short_chain import patch

ROOT = Path(__file__).resolve().parents[1]
UNITS = {3:2,4:3,5:4,6:4}


def shares(ring):
    """Six times the contributions to the pentagon-covered vertex and defect sums."""
    vertices = residual = 0
    for fan in ring:
        multiplicity = 1+fan.count(5)
        if 6 % multiplicity:
            raise ValueError('unexpected pentagon multiplicity')
        w = 6 // multiplicity
        vertices += w
        residual += w*(8-sum(UNITS[a] for a in fan))
    return vertices,residual


def fits(fan,trace):
    head,tail,closed=trace
    if closed:
        return head==fan
    return (len(head)+len(tail)<=len(fan) and fan[:len(head)]==head
            and (not tail or fan[-len(tail):]==tail))


def run():
    rows = json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
    open_rows=[v for v in rows.values() if 'open' in v['closure_status'] and v['id']!='H381']
    options={ring:shares(ring) for row in open_rows for ring in orientations(row['fans'])}
    all_shares=frozenset(options.values())
    @cache
    def matching(trace):
        return frozenset(share for belt,share in options.items()
                         if all(fits(f,t) for f,t in zip(belt,trace)))
    @cache
    def possible_sums(menus):
        totals={(0,0)}
        for menu in menus:
            totals={(v+w,s+t) for v,s in totals for w,t in menu if s+t<=72}
        return totals
    allowed,registered,_=dependencies()
    with ZipFile(ARCHIVE) as archive:
        archived={uid for _,uid,_ in source_maps(archive)}
    no_z={uid for uid,fs in maximal_maps().values() if sum(len(r)==5 for r,_ in fs)==6}
    closed_pentagons=set().union(*(set(r['types']) for r in rows.values()
                                  if 'open' not in r['closure_status']))
    if not (registered|closed_pentagons|no_z)<=archived or len(no_z)!=7:
        raise ValueError('missing closed-class witness')
    outcomes=Counter()
    polygon_only=Counter()
    for ring,word in sorted(allowed):
        menus=[matching(trace) for _,trace in partial_pentagons(patch(ring,word))]
        if len(menus)>6:
            continue
        menus.extend([all_shares]*(6-len(menus)))
        ordinary=[(angle,*fan) for angle,fan in zip(FACE,ring) if 5 not in fan]
        root_residual=sum(12-sum(UNITS[a] for a in star) for star in ordinary)
        ns=set()
        polygon_ns=set()
        for pv,ps in possible_sums(tuple(menus)):
            if pv%6 or ps%6:
                continue
            leftover=12-root_residual-ps//6
            if leftover<0:
                continue
            accounted_vertices=pv//6+len(ordinary)
            # Each remaining ordinary vertex has 1 <= s <= 6.
            if not ordinary and not leftover:
                polygon_ns.add(accounted_vertices)
            ns.update(range(accounted_vertices+(leftover+5)//6,accounted_vertices+leftover+1))
        outcomes.update(ns)
        polygon_only.update(polygon_ns)
    pending=sum(sum(len(r)==5 for r,_ in fs)==6 for _,_,_,fs in pending_sources())
    if pending:
        raise ValueError('an unclassified saved map requires separate treatment')
    return dict(usable_open_pentagon_belts=len(open_rows),open_trapezoid_words=len(allowed),
                six_pentagon_pending_maps=pending, six_pentagon_no_trapezoid_types=len(no_z),
                six_pentagon_sites_only_words_by_vertices=dict(sorted(polygon_only.items())),
                compatible_open_root_words_by_vertices=dict(sorted(outcomes.items())))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
