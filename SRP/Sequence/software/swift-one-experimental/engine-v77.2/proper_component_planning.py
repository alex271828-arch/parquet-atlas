"""Pure structural selection for the proper-extension component producer."""
import rigid_core_planning,proper_piece_planning
from time import monotonic
KIND="proper_extension_component_cover"

def select(faces,*,base_face=None):
    """First supported structurally reconstructible core; no rigidity claim."""
    for core in rigid_core_planning.discover(faces):
        if base_face is not None and not 0<=base_face<len(core['core_faces']):continue
        plan=proper_piece_planning.plan(core['core_faces'],base_face=base_face)
        if not plan['supported']:continue
        choice=plan['selected']
        return dict(core=core,recipe=choice,base_face=choice['base_face'],
            component_cover_kind=KIND,context_free=True)
    return None


def select_general(faces, *, deadline=None, native=None):
    """A two-circle original-face cover, without a polygon-group hypothesis.

    Native prefixes only nominate vertex sets. Rebuild each core from original
    faces and check its complete finite extension independently. Counts order
    work; they assert neither rigidity nor independence. A nonsquare closure
    can exclude domains but cannot certify roots with the existing certifier.
    All unresolved domains then remain OPEN.
    """
    import native_planning
    def check():
        if deadline is not None and monotonic() >= deadline:
            raise TimeoutError('Two-parameter core planning allowance exhausted')
    check()
    vertices={v for face in faces for v in face}
    cores=rigid_core_planning.discover(faces)
    seen={tuple(core['core_face_ids']) for core in cores}
    if native is None:native=native_planning.select(faces)
    for context in native.get('candidates',[]):
        check()
        known=set(context['known_labels'])
        if known==vertices:continue
        core=rigid_core_planning.candidate(faces,vertices-known)
        if core is None:continue
        key=tuple(core['core_face_ids'])
        if key in seen:continue
        seen.add(key)
        core['discovery_method']='induced_original_faces_of_native_prefix'
        cores.append(core)
    cores.sort(key=lambda c:(
        c['ranking_only']['constraint_count'] < c['ranking_only']['coordinate_count'],
        len(c['core_vertices']),len(c['core_faces']),
        c['finite_extension']['binary_steps'],c['core_face_ids']))
    for core in cores:
        check()
        planning=proper_piece_planning.plan(core['core_faces'])
        if not planning['supported']:continue
        choice=planning['selected']
        return dict(core=core,recipe=choice,base_face=choice['base_face'],
            component_cover_kind=KIND,context_free=True,
            routing_rule='original_face_two_parameter_core_with_finite_extension')
    return None

