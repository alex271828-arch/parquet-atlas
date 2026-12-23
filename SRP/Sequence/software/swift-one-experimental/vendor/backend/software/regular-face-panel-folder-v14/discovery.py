"""Breadth-first discovery of early mixed closure rows from panel coordinates.

Structural search uses unit sphere intersections with two adjacent center rays,
and exact regular panel/contact development. No geometry values are inputs.
"""
from itertools import combinations


def sphere_choices(surface, known):
    """Every new vertex and every center triple supported by the two-unit-ray formula."""
    for v in surface.neighbors.keys()-known:
        nbr = surface.neighbors[v] & known
        for a in nbr:
            for b,c in combinations(sorted(surface.neighbors[a] & nbr),2):
                yield v,(a,b,c)


def closing_panels(surface, added, known, used):
    """A newly formed panel corner whose two placed sides still need its diagonal."""
    for _,_,fi in surface.stars[added]:
        f = surface.faces[fi]
        if len(f)<4:
            continue
        for i,x in enumerate(f):
            y,z = f[i-1],f[(i+1)%len(f)]
            if added not in (y,z) or not {x,y,z}<=known or tuple(sorted((y,z))) in used:
                continue
            if not {tuple(sorted((x,y))),tuple(sorted((x,z)))}<=used:
                continue
            yield fi,x,y,z


def grow_first(surface,initial,max_heights=3):
    """Enumerate spheres in every order. A signed closure must use the same previous lifts."""
    layer=[(frozenset(initial),frozenset(),())]
    for depth in range(max_heights):
        next_layer=[]
        seen=set()
        for known, used, program in layer:
            for v,anchors in sphere_choices(surface,known):
                after=known | {v}
                bars=used | {tuple(sorted((v,a))) for a in anchors}
                path=program+((v,anchors),)
                for panel in closing_panels(surface,v,after,bars):
                    yield path,panel
                # Known distances and chosen sphere rows determine the finite fiber,
                # irrespective of the order of independent previously placed tips.
                key=after,bars
                if key not in seen:
                    seen.add(key)
                    next_layer.append((after,bars,path))
        layer=next_layer


def contact_extensions(surface,known):
    """All proper contact transfers possible after placing two adjacent faces."""
    for v,ids in surface.contacts.items():
        around=frozenset().union(*(surface.faces[i] for i in ids))
        if around<=known:
            continue
        for a,b in zip(ids,ids[1:]+ids[:1]):
            if set(surface.faces[a])<=known and set(surface.faces[b])<=known:
                yield v,around-known
                break


def grow_second(surface, known):
    """After closing a panel, enumerate a sphere, a free contact, and all fourth-neighbor bars."""
    for v,anchors in sphere_choices(surface,known):
        after=known|{v}
        for contact,developed in contact_extensions(surface,after):
            shelf=after|developed
            for w,centers in sphere_choices(surface,shelf):
                for extra in surface.neighbors[w]&shelf-set(centers):
                    yield (v,anchors),contact,developed,(w,centers),extra
