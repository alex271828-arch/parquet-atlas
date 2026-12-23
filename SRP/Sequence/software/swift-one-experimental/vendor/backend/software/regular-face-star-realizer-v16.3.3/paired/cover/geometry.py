"""Check the incidence preconditions of the paired-contact, five-lift fast chart."""
from hashlib import sha256
import json


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


# Each cyclic order below is an obligation on the chosen *input* subfragment.
# These operations can only run after the planner has found and labeled its two
# closures. No source case, vertex numbers, fold pairs or sampled points enter.
PANELS = [
    'base0 left_tip base1',
    'base1 left_tip left_far left_next left_inner',
    'base0 base1 base2 base3 base4',
    'left_next left_far second_right',
    'left_inner left_next first_left',
    'base1 left_inner base2',
    'base3 base2 right_inner',
    'base4 base3 right_tip',
    'left_next second_right second_left',
    'first_left left_next second_left',
    'left_inner first_left bridge',
    'base2 left_inner bridge',
    'right_inner base2 bridge',
    'base3 right_inner right_next right_far right_tip',
    'second_left second_right terminal_far',
    'first_left second_left terminal',
    'bridge first_left terminal terminal_next first_right',
    'right_inner bridge first_right',
    'right_next right_inner first_right',
    'second_left terminal_far terminal_other terminal_partner terminal',
    'terminal_next terminal terminal_partner',
]


def cyckey(f):
    directions=(tuple(f),tuple(reversed(f)))
    return min(a[i:]+a[:i] for a in directions for i in range(len(a)))


def validate(faces,selection):
    roles=selection['roles']
    required={x for row in PANELS for x in row.split()}
    if not required <= set(roles) or len({roles[x] for x in required})!=len(required):
        raise ValueError('Missing or non-injective geometric roles')
    actual={cyckey(f):i for i,f in enumerate(faces)}
    if len(actual)!=len(faces):
        raise ValueError('Repeated face cycles')
    ids=[]
    for row in PANELS:
        cycle=[roles[x] for x in row.split()]
        index=actual.get(cyckey(cycle))
        if index is None:
            raise ValueError('Required cyclic regular panel is missing: '+row)
        ids.append(index)
    for r in ('base1','base3','terminal'):
        v=roles[r]
        neighbors=[i for i,f in enumerate(faces) if v in f]
        if len(neighbors)!=4 or not set(neighbors)<=set(ids):
            raise ValueError('Contact is not a complete four-sector star')
        if sorted(len(faces[i]) for i in neighbors)!=[3,3,5,5]:
            raise ValueError('Contact does not have the alternating sectors')
    expected=[[roles['base0'],roles['base1']],[roles['base3'],roles['base4']]]
    if [list(e) for e in selection['seed_edges']]!=expected:
        raise ValueError('Mismatched directed seed edges')
    return ids
