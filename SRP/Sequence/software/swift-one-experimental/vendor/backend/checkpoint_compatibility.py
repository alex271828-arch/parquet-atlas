"""Explicit compatibility contract for the v2.3.7 release.

Historical checkpoints retain their original parameterization and sign masks.
The reflection reduction has a separate absence-only domain and provenance;
it never reinterprets an old frontier or merges positive realizations.
Every implementation source is bound by the release manifest before the
historical checkpoint identity is returned. Coverage is checked by each route.
"""
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUFFIXES = {'.py', '.cpp', '.hpp', '.h', '.in'}
SEMANTIC_ENGINE_IDENTITY = ('cb19e20581ca029b760dc256481fcd2e5404487f2dba0bc2cdf8e600fbc00adc:'
                            'c3ade512429275c6f09c87d0569898433bb0fdee697459d258703db6e5db4d4b')
REVIEWED_CHANGES = {
    'input_policy.py': 'Allow only the exact immutable release compatibility manifest as implementation metadata.',
    'reference.py': 'Use the verified historical checkpoint identity.',
    'rigid_region.py': 'Preserve seed evidence and approved historical native coverage identities; record actual implementation separately and retain all old domains.',
    'receipts.py': 'Retain legacy evidence checks; authenticate the separate complete reflection exclusion.',
    'folder.py': 'Preserve legacy routes and add a supervised absence-only reflection lane with separate checkpoints.',
    'disk/engine.py': 'Accept only authenticated original or v2.3.0 disk source stamps without rewriting saved markers.',
    'disk/search.py': 'Resume only explicitly approved default native kernels, retain the saved domain identity and record current implementation separately.',
    'disk/pursuit.py': 'Preserve historical conditioning holds under unchanged legacy arithmetic; all domains remain open.',
    'disk/focus.py': 'Share immutable construction nominations with the reflection lane; preserve original chart parameters and allocation.',
    'conditioning_probe.py': 'Keep historical diagnostic holds under unchanged legacy arithmetic; no cells or sign masks removed.',
    'batch/finish_fold_cells.py': 'Retain bound exact uniqueness results under the explicitly approved unchanged default compiler semantics.',
    'batch/resolve.py': 'Forward retained-cell limit, record implementation, avoid identical publication rewrites.',
    'batch/proper_listing.py': 'Avoid rewriting byte-identical proper-realization banks.',
    'completion_eligibility.py': 'Shared original finisher structural conditions; advisory scheduling only.',
    'disk/compile.py': 'Opt-in reflection construction only; historical registration keeps its parameterization and sign enumeration.',
    'disk/kernel.cpp': 'Add a necessary reflection operation and bounded dyadic coordinates; preserve conservative unresolved output.',
    'disk/reflection_support.py': 'Recognize exact equal-distance witnesses and proven noncollinear centre bounds.',
    'disk/reflection.py': 'Separate complete signed reflection cover, construction ranking, persistent frontier and absence-only verdict.',
    'disk/nomination.py': 'Share input-bound immutable focus nominations to avoid duplicate planning.',
    'checkpoint_compatibility.py': 'Verify this explicit source compatibility contract.'}

REVIEWED_CHANGES.update({
    'geometric_rules.py': 'One exact face-derived rule implementation shared with the necessary filter; no chart coordinates or signs.',
    'disk/shared_constraints.py': 'Add proved distances and coplanarity only as necessary native predicates on unchanged constructed coordinates.',
    'disk/fallback_policy.py': 'Shared signed-height and whole-circle work policy; unresolved configurations remain in their original domain.',
    'disk/deep.py': 'Use the shared fallback policy for native construction pilots; pilots select work without issuing verdicts.',
    'disk/link.py': 'Declare the shared fallback controls for mapped native covers; coordinate maps and original domains remain unchanged.',
    'batch/terminal/uniqueness.py': 'Read explicitly bound per-level frontier filenames after a same-depth necessary recheck; retain the old filename convention as fallback. Uniqueness mathematics is unchanged.',
    'disk/compile.py': 'Preserve construction and sign order; attach shared exact necessary predicates only to native covers.',
    'disk/kernel.cpp': 'Add division-free necessary coplanarity tests; existing coordinate operations and interval coverage remain intact.',
    'disk/reflection_support.py': 'Use shared exact witness hypotheses while preserving every recorded original reflection construction.',
    'disk/reflection.py': 'Use shared fallback policy on the original full cover; retain saved bindings and recheck unresolved regions once after a policy change.',
    'disk/search.py': 'Apply shared fallback policy to original domains and revisit retained regions once before retirement under the new policy.',
    'rigid_region.py': 'Apply shared native fallback policy to unchanged signed rigid seeds and retained fold regions.',
    'receipts.py': 'Validate exact allowlisted old reflection domains and native provenance; retain all coverage and zero-frontier checks.'})

REVIEWED_CHANGES.update({
    'continuation_policy.py': 'Declare route lifecycles and interpret producer stop reasons; no geometric verdict or checkpoint mutation.',
    'folder.py': 'Requeue accepted bounded turns and park genuine limits using shared lifecycle data; preserve fair allocation, interruption and total time allowance.',
    'selection/dual_star.py': 'Publish time-slice versus depth/row/unsupported stop metadata from existing search state; unchanged domains and constraints.',
    'rigid_region.py': 'Publish explicit continuation state and atomically checkpoint partial screening/repair cursors; preserve untouched masks, approved native bindings and every signed seed. Subdivide only completed levels.',
    'disk/pursuit.py': 'Publish bounded-turn and exhaustion metadata without changing the equation queue or construction domains.',
    'disk/reflection.py': 'Publish bounded-turn and exhaustion metadata; same input, plans, full signed covers and per-level coverage.',
    'disk/kernel.cpp': 'Bounded nested auxiliary covers and division-free local necessary constraints; limits retain the offered branch and old chart/sign meanings are unchanged.',
    'disk/third_fold.hpp': 'Use a scoped auxiliary interval for nested dihedral covers and a shared conservative work limit; preserve both signs and complete angle coverage.',
    'disk/compile.py': 'Bind continuation resource controls without changing compiled constructions, recorder operations or sign order.',
    'disk/link.py': 'Bind the same continuation controls in mapped native covers; all coordinate maps and lookup domains remain unchanged.',
    'disk/fallback_policy.py': 'Declare nested-continuation depth and work limits as shared data; refresh every control and retain all unproved cells.'})


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def code_inventory(root=HERE):
    return {p.relative_to(root).as_posix(): digest(p)
            for p in sorted(root.rglob('*')) if p.is_file() and p.suffix in SUFFIXES}


def actual_engine_identity(root=HERE):
    solver=sha256()
    for directory in (root,root/'software',root/'selection',root/'square',root/'disk',root/'crosschart'):
        files=directory.rglob('*') if directory==root/'software' else directory.glob('*')
        for p in sorted(f for f in files if f.suffix in SUFFIXES and f.is_file()):
            solver.update(str(p.relative_to(root)).encode()+b'\0')
            solver.update(sha256(p.read_bytes()).digest())
    batch=sha256()
    for p in sorted((root/'batch').rglob('*.py')):
        batch.update(str(p.relative_to(root/'batch')).encode()+b'\0')
        batch.update(p.read_bytes())
    return solver.hexdigest()+':'+batch.hexdigest()


@lru_cache(maxsize=1)
def verified_manifest():
    path=HERE/'compatibility-manifest.json'
    manifest=json.loads(path.read_bytes())
    if (manifest.get('format')!='srp-explicit-checkpoint-compatibility-1'
            or manifest.get('release')!='2.3.7'
            or manifest.get('semantic_engine_identity')!=SEMANTIC_ENGINE_IDENTITY
            or manifest.get('reviewed_changes')!=REVIEWED_CHANGES):
        raise ValueError('Unrecognized checkpoint compatibility manifest')
    original=manifest['original_sources'];expected=manifest['implementation_sources']
    changed={p for p in original.keys()|expected.keys() if original.get(p)!=expected.get(p)}
    if changed!=set(REVIEWED_CHANGES):
        raise ValueError('Unreviewed source change in compatibility manifest')
    actual=code_inventory()
    if actual!=expected:
        bad=sorted(p for p in actual.keys()|expected.keys() if actual.get(p)!=expected.get(p))
        raise ValueError('Unlisted implementation change: '+', '.join(bad[:8]))
    if actual_engine_identity()!=manifest['implementation_engine_identity']:
        raise ValueError('Changed actual engine identity')
    return manifest


def engine_identity():
    return verified_manifest()['semantic_engine_identity']


def software_identity():
    return engine_identity().split(':')[0]


def implementation_identity():
    return verified_manifest()['implementation_engine_identity']


def conditioning_identity():
    """A changed fallback policy revives diagnostic holds, never deletes them."""
    verified_manifest()
    from disk.fallback_policy import identity
    return 'shared-evaluation:'+sha256(json.dumps(identity(),sort_keys=True).encode()).hexdigest()


def conditioning_probe_identity():
    """Authenticated historical probe semantics, not a verdict identity."""
    verified_manifest()
    return '2f6dba53aaaf424c2e6fc2440e8cf2af0680fa8355fa2f966d5a643fa0b00376'


# These are exact ordered source digests, not wildcard/version permissions.
# The reviewed kernels retain all coordinate operations and branch meanings.
# v237 adds only proved necessary predicates and shared conservative fallback
# work. Old exclusions remain valid and old survivors retain their meaning.
# Reflection op6 has a separate exact native allowlist below.
DEFAULT_NATIVE_IMPLEMENTATION = '42da74ab7853fbc6e63e151f7d74ff1cfe955f0bb389e7ae01a06efc22c680f2'
DEFAULT_NATIVE_PREDECESSOR = '6656b73bef32d870ecd414fdce855982aa8166e86bb38d0216d1ef6425740b39'
DEFAULT_COMPILER_IMPLEMENTATION = '3656a46c61e249b4fbd7becde587bea0e682a431870e38f83b7f4ce7b436c1ec'
DEFAULT_COMPILER_PREDECESSOR = '981c1577885f45abfd052a9b1b392bfbcc31d2afa954c6b51a5cac96a04ee19f'
DEFAULT_NATIVE_V235 = '0408732dc4789a1ccefc19b6515e9b00141b1df03e32b802c7bdccbd62009bd3'
DEFAULT_COMPILER_V235 = '963ac133a379ac6d7ac1bcbab1a8a4174a59e048ed1f69ae05711c80c7a70b37'
DEFAULT_NATIVE_V236 = '05f7318aee5607575e58b7d1c1a97e7a6495a3ec140b480616071a099a657c66'
DEFAULT_COMPILER_V236 = '5587a2653f4b75e40354378ce99604d879aa956ad529d74e64b955630fa7ba3a'


def default_native_keys(implementation):
    """Approved keys for unchanged default-program coordinates and signs."""
    verified_manifest()
    if implementation!=DEFAULT_NATIVE_IMPLEMENTATION:
        raise ValueError('Unreviewed default native implementation')
    return (DEFAULT_NATIVE_IMPLEMENTATION,DEFAULT_NATIVE_V236,DEFAULT_NATIVE_V235,DEFAULT_NATIVE_PREDECESSOR)


def default_native_checkpoint_key(implementation,saved=None):
    """Keep an approved old checkpoint key; never rewrite its selection binding.

    The caller still checks input, plan, coordinates, sign masks and frontier.
    This does not authorize interpreting a reflection chart as a legacy one.
    """
    allowed=default_native_keys(implementation)
    if saved is None:return implementation
    if saved not in allowed:raise ValueError('Unreviewed saved default native kernel')
    return saved


def default_compiler_compatible(saved):
    """Reviewed compilers retain the exact reconstruction recorder's sequence."""
    verified_manifest()
    if digest(HERE/'disk/compile.py')!=DEFAULT_COMPILER_IMPLEMENTATION:
        raise ValueError('Unreviewed default compiler implementation')
    return saved in (DEFAULT_COMPILER_IMPLEMENTATION,DEFAULT_COMPILER_V236,DEFAULT_COMPILER_V235,DEFAULT_COMPILER_PREDECESSOR)


def reflection_implementation_compatible(saved,current):
    """Exact reviewed source tuples only; plans and masks are checked separately."""
    manifest=verified_manifest()
    return (current==manifest['reflection_current']
            and saved in manifest['reflection_implementations'])


def reflection_native_checkpoint_key(current,saved=None):
    verified_manifest()
    if current!=DEFAULT_NATIVE_IMPLEMENTATION:
        raise ValueError('Unreviewed reflection native implementation')
    if saved is None:return current
    if saved not in (DEFAULT_NATIVE_IMPLEMENTATION,DEFAULT_NATIVE_V236,DEFAULT_NATIVE_V235):
        raise ValueError('Unreviewed reflection native checkpoint')
    return saved


def disk_driver_identity(sources,current):
    manifest=verified_manifest()
    key='|'.join(sources)
    row=manifest['disk_drivers'].get(key)
    if row is None or row['implementation_sha256']!=current:
        raise ValueError('Unlisted disk driver implementation')
    return row['checkpoint_sha256']



def disk_source_identity(algorithm):
    """Canonical semantic stamp for either established disk-wrapper route."""
    row=verified_manifest()['disk_source_stamps'].get('|'.join(algorithm))
    if row is None:
        raise ValueError('Unlisted disk source-stamp route')
    return dict(row['original'])


def disk_source_compatible(saved,expected,algorithm):
    """Accept exact old or v2.3.0 provenance with the identical input.

    The saved file stays immutable. This does not accept changed faces, a
    subset of algorithm sources, or arbitrary new implementation hashes.
    """
    row=verified_manifest()['disk_source_stamps'].get('|'.join(algorithm))
    if row is None or expected.get('program_sources')!=row['original']:
        raise ValueError('Unlisted disk source-stamp route')
    return (set(saved)==set(expected)=={'faces_sha256','program_sources'}
            and saved['faces_sha256']==expected['faces_sha256']
            and saved['program_sources'] in (row['original'],row['v2.3.0']))


def finisher_identity(current):
    row=verified_manifest()['finisher']
    if row['implementation_sha256']!=current:
        raise ValueError('Unlisted completion implementation')
    return row['checkpoint_sha256']


def publish_compatibility(directory):
    """Separate implementation provenance; never modify checkpoint evidence."""
    m=verified_manifest()
    receipt=dict(release=m['release'],format=m['format'],
                 semantic_engine_identity=engine_identity(),
                 implementation_engine_identity=implementation_identity(),
                 compatibility_manifest_sha256=digest(HERE/'compatibility-manifest.json'),
                 reviewed_changes=m['reviewed_changes'])
    path=Path(directory)/'implementation-v2.3.7.json'
    encoded=(json.dumps(receipt,indent=2)+'\n').encode()
    if path.exists():
        if path.read_bytes()!=encoded:
            raise ValueError('Changed saved v2.3.7 implementation provenance')
        return receipt
    temporary=path.with_name('.'+path.name+'.tmp')
    temporary.write_bytes(encoded);temporary.replace(path)
    return receipt
