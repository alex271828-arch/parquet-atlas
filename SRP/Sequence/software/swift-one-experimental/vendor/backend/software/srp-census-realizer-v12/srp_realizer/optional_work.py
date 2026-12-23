"""Hard bounds for optional exact strategies; failure preserves the caller's branch.

POSIX fork keeps large exact input DAGs and completed metric caches intact.
The parent never pickles input or receives symbolic pickle objects. A child
writes bounded inert JSON with the ordinary exact-expression DAG format;
native symbolic code, output encoding and transmission all remain inside the
same wall/RSS allowance. Fork is used only for optional work: unsupported
platforms, a native-library fork failure or any unfinished worker return to
the caller's existing exhaustive route. No timeout proves nonexistence.
"""
from collections import OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
import ctypes
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
try:
    import resource
except ImportError:  # Unsupported hosts simply retain the ordinary strategy.
    resource = None
import signal
import struct
import sys
import tempfile
import time

import sympy as S
from .arithmetic import Undecided, encode_points, decode_points
from .result_contracts import require_complete


DEFAULT_SECONDS = 300.0
MAX_RSS_BYTES = 2 * 1024**3
MAX_RESULT_BYTES = 16 * 1024**2
MAX_EVENT_BYTES = 8 * 1024**2
MAX_RESULT_NODES = 200000
MAX_RESULT_DEPTH = 128
MAX_SCALAR_BITS = 16384
MAX_DAG_ARITY = 256
MAX_FIELD_DEGREE = 64
MAX_FIELD_VALUES = 2048
_POLL_SECONDS = 0.025
_PROOF_CACHE = OrderedDict()
_FAILED_METRICS = set()
_FAILED_ALLOWANCES = {}
_SCOPE = ContextVar('optional_exact_budget', default=None)
_WORKER = False
_EVENT_PATH = None
_EVENT_LIMIT = MAX_EVENT_BYTES


@dataclass
class _Budget:
    seconds: float
    spent: float = 0.0


@contextmanager
def budget_scope(seconds=DEFAULT_SECONDS):
    """Share an optional-work allowance; ordinary solver work is not charged."""
    existing = _SCOPE.get()
    if existing is not None:
        yield existing
        return
    value = float(seconds)
    if not math.isfinite(value) or value < 0:
        raise ValueError('Optional allowance must be finite and nonnegative')
    token = _SCOPE.set(_Budget(value))
    try:
        yield _SCOPE.get()
    finally:
        _SCOPE.reset(token)


def remaining_seconds():
    scope = _SCOPE.get()
    return DEFAULT_SECONDS if scope is None else max(0.0, scope.seconds-scope.spent)


def budget_available():
    return remaining_seconds() > 0


def _key(key):
    # Keys describe exact metrics, not rounded approximations or candidate IDs.
    text = json.dumps(key, sort_keys=True, separators=(',', ':'), allow_nan=False)
    if len(text) > 65536:
        raise ValueError('Optional metric key is too large')
    return text


def _cache_put(key, result):
    if not isinstance(result, dict) or result.get('complete') is not True:
        raise ValueError('Only complete exact metric proofs may be cached')
    _PROOF_CACHE[key] = result
    _PROOF_CACHE.move_to_end(key)
    while len(_PROOF_CACHE) > 32:
        _PROOF_CACHE.popitem(last=False)
    _FAILED_METRICS.discard(key)
    _FAILED_ALLOWANCES.pop(key, None)


def metric_cached(key):
    value = _PROOF_CACHE.get(_key(key))
    # Copy plain proof data: a caller may annotate its own returned certificate.
    return None if value is None else json.loads(json.dumps(value, allow_nan=False))


def metric_begin(key, allowance=None):
    """Admit a metric before heavy work; a prior unfinished attempt may skip it."""
    canonical = _key(key)
    if allowance is None:
        if canonical in _FAILED_METRICS:
            return False
    else:
        allowance = float(allowance)
        if not math.isfinite(allowance) or allowance <= 0:
            raise ValueError("Metric allowance must be finite and positive")
        if allowance <= _FAILED_ALLOWANCES.get(canonical, 0):
            return False
    if _WORKER:
        _event(dict(type='metric_begin', key=canonical, allowance=allowance))
    return True


def metric_complete(key, result):
    canonical = _key(key)
    # JSON roundtrip also rejects non-protocol symbolic or mutable objects.
    value = json.loads(json.dumps(result, allow_nan=False))
    _cache_put(canonical, value)
    if _WORKER:
        _event(dict(type='metric_complete', key=canonical, result=value))


class _Limit(Exception):
    pass


def _json_write(path, value, maximum, *, append=False):
    """Stream JSON inside the worker; partial records are never committed."""
    size = path.stat().st_size if append and path.exists() else 0
    mode = 'ab' if append else 'wb'
    with path.open(mode) as output:
        for text in json.JSONEncoder(separators=(',', ':'), allow_nan=False).iterencode(value):
            chunk = text.encode('utf-8')
            size += len(chunk)
            if size+1 > maximum:
                raise _Limit('Optional output size allowance exhausted')
            output.write(chunk)
        output.write(b'\n')


def _event(value):
    if _EVENT_PATH is not None:
        _json_write(_EVENT_PATH, value, _EVENT_LIMIT, append=True)


def _progress(event, payload=None, **kwargs):
    # Progress is evidence only. Bounded proof/cache events use their own types.
    from .runner import json_value
    _event(dict(type='progress', event=str(event), payload=json_value(dict(payload or {}, **kwargs))))


def _pack(value, maximum_nodes):
    """Encode ordinary containers and exact scalars without executable pickle."""
    scalars = {}; scalar_ids = {}; visited = 0
    def walk(item, depth=0):
        nonlocal visited
        visited += 1
        if visited > maximum_nodes or depth > MAX_RESULT_DEPTH:
            raise _Limit('Optional result structure allowance exhausted')
        if isinstance(item, S.Basic):
            key = id(item)
            if key not in scalar_ids:
                scalar_ids[key] = len(scalars)
                scalars[scalar_ids[key]] = (item, S.Integer(0), S.Integer(0))
            return ['s', scalar_ids[key]]
        if item is None or isinstance(item, (bool, str, int, float)):
            if isinstance(item,int) and item.bit_length()>MAX_SCALAR_BITS:
                raise _Limit('Optional integer size allowance exhausted')
            return ['p', item]
        if isinstance(item, dict):
            return ['d', [[walk(k,depth+1),walk(v,depth+1)] for k,v in item.items()]]
        if isinstance(item, (list, tuple)):
            return ['t' if isinstance(item,tuple) else 'l', [walk(x,depth+1) for x in item]]
        raise TypeError('Unsupported optional result type: '+type(item).__name__)
    structure = walk(value)
    encoded = encode_points(scalars)
    if len(encoded['nodes']) > maximum_nodes:
        raise _Limit('Optional exact-expression DAG allowance exhausted')
    _validate_dag(encoded, maximum_nodes)
    return dict(structure=structure, scalars=encoded)


def _validate_dag(encoded, maximum_nodes):
    if encoded.get('format') != 'exact-expression-dag-v1' or len(encoded['nodes']) > maximum_nodes:
        raise ValueError('Invalid optional scalar protocol')
    # The shared decoder only constructs exact rational/Add/Mul/Pow DAG nodes
    # with evaluate=False. It never parses an arbitrary symbolic expression.
    for index,node in enumerate(encoded['nodes']):
        if not isinstance(node,list) or not node or node[0] not in ('Q','Add','Mul','Pow'):
            raise ValueError('Unsupported optional exact node')
        if node[0] == 'Q':
            if (len(node)!=3 or not all(isinstance(x,int) and x.bit_length()<=MAX_SCALAR_BITS
                                      for x in node[1:]) or not node[2]):
                raise ValueError('Invalid optional rational')
        else:
            if node[0]=='Pow' and len(node)!=3:
                raise ValueError('Invalid optional power arity')
            if node[0] in ('Add','Mul') and not 2<=len(node)<=MAX_DAG_ARITY+1:
                raise ValueError('Invalid optional sum/product arity')
            if any(not isinstance(i,int) or not 0<=i<index for i in node[1:]):
                raise ValueError('Invalid optional DAG edge')
    if len(encoded['points'])>maximum_nodes:
        raise ValueError('Too many optional scalar roots')
    for key,roots in encoded['points'].items():
        if (not key.isdecimal() or len(key)>12 or len(roots)!=3 or
                any(not isinstance(i,int) or not 0<=i<len(encoded['nodes']) for i in roots)):
            raise ValueError('Invalid optional scalar roots')


def _unpack(payload, maximum_nodes):
    """Decode only bounded lazy exact DAGs and inert container tags."""
    encoded = payload['scalars']
    _validate_dag(encoded,maximum_nodes)
    scalars = decode_points(encoded, {})
    visited = 0
    def walk(node, depth=0):
        nonlocal visited
        visited += 1
        if visited > maximum_nodes or depth > MAX_RESULT_DEPTH or not isinstance(node,list) or len(node)!=2:
            raise ValueError('Invalid optional result structure')
        tag,value = node
        if tag=='p':
            if value is not None and not isinstance(value,(bool,str,int,float)):
                raise ValueError('Invalid optional primitive')
            if isinstance(value,int) and value.bit_length()>MAX_SCALAR_BITS:
                raise ValueError('Invalid optional integer')
            return value
        if tag=='s':return scalars[value][0]
        if tag=='d':return {walk(k,depth+1):walk(v,depth+1) for k,v in value}
        if tag in ('t','l'):
            values=[walk(x,depth+1) for x in value]
            return tuple(values) if tag=='t' else values
        raise ValueError('Unknown optional result tag')
    return walk(payload['structure'])


def _resident_bytes(pid):
    if sys.platform=='darwin':
        library = ctypes.CDLL('/usr/lib/libproc.dylib')
        buffer = ctypes.create_string_buffer(1024)
        count = library.proc_pidinfo(int(pid),4,0,buffer,len(buffer))
        return struct.unpack_from('QQ',buffer.raw)[1] if count>=16 else None
    if sys.platform.startswith('linux'):
        try:
            resident = int(Path(f'/proc/{pid}/statm').read_text().split()[1])
            return resident*os.sysconf('SC_PAGE_SIZE')
        except (OSError,ValueError,IndexError):return None
    return None


def _export_field(arithmetic, answer):
    """Carry completed native field arithmetic, never ask the parent to adjoin."""
    if (arithmetic is None or not isinstance(answer,dict) or not answer.get('poses') or
            not hasattr(arithmetic,'_field_generators')):
        return None
    field=arithmetic.K
    degree=field.mod.degree()
    if not 1<=degree<=MAX_FIELD_DEGREE:
        raise _Limit('Optional prepared field exceeds the transfer allowance')
    generators=tuple(arithmetic._field_generators)
    selected=[];seen=set()
    def remember(expression, required=False):
        if id(expression) in seen:return
        seen.add(id(expression))
        value=arithmetic._field_values.get(expression)
        if value is None and required:
            value=arithmetic._field_value(expression)  # Still inside the hard worker bound.
        if value is not None:
            selected.append((expression,[S.QQ.to_sympy(c) for c in value.to_list()]))
            if len(selected)>MAX_FIELD_VALUES:
                raise _Limit('Optional prepared-field cache exceeds the transfer allowance')
    for generator in generators:remember(generator,required=True)
    visited=set();pending=[]
    for pose in answer['poses']:
        for xyz in pose.get('points',{}).values():
            for scalar in xyz:
                scalar=S.sympify(scalar);remember(scalar);pending.append(scalar)
    while pending:
        scalar=pending.pop()
        if id(scalar) in visited:continue
        visited.add(id(scalar))
        if len(visited)>MAX_RESULT_NODES:
            raise _Limit('Optional prepared-field expression allowance exhausted')
        if scalar.is_Pow and scalar.exp.is_Rational and not scalar.exp.is_Integer:
            remember(scalar)
        pending.extend(scalar.args)
    return dict(degree=degree,polynomial=[S.QQ.to_sympy(c) for c in field.mod.to_list()],
                primitive=field.ext.root,generators=generators,values=selected)


def _admit_field(arithmetic, state):
    """Rebuild the supplied field with rational operations only, then commit.

    SymPy's (minimal polynomial, exact primitive) constructor copies the
    supplied defining polynomial. It performs neither primitive_element nor
    minpoly/field_isomorphism. The native representations came from this same
    arithmetic object's fork, after exact field construction there.
    """
    if state is None:return
    if arithmetic is None:raise ValueError('Prepared field has no parent arithmetic')
    degree=state['degree'];coefficients=state['polynomial'];generators=state['generators']
    entries=state['values']
    if (not isinstance(degree,int) or not 1<=degree<=MAX_FIELD_DEGREE or
            len(coefficients)!=degree+1 or coefficients[0]!=1 or
            not all(isinstance(c,S.Rational) for c in coefficients) or
            not 1<=len(generators)<=MAX_FIELD_DEGREE or len(entries)>MAX_FIELD_VALUES):
        raise ValueError('Invalid optional prepared field')
    t=S.Dummy('optional_field')
    polynomial=S.Poly.from_list(coefficients,t,domain=S.QQ)
    field=S.QQ.algebraic_field((polynomial,state['primitive']))
    values={}
    for expression,representation in entries:
        if (not isinstance(expression,S.Basic) or len(representation)>degree or
                not all(isinstance(c,S.Rational) for c in representation)):
            raise ValueError('Invalid optional field representation')
        values[expression]=field.dtype([S.QQ.convert(c) for c in representation],field.mod,S.QQ)
    if not all(generator in values for generator in generators):
        raise ValueError('Optional field omitted a generator representation')
    # No parent state changes before the whole packet is accepted.
    arithmetic.K=field
    arithmetic._field_generators=tuple(generators)
    arithmetic._field_degree=degree
    arithmetic._field_values=values
    arithmetic._field_failures.clear()
    arithmetic._radical_aliases.clear()


def _worker_entry(work, args, kwargs, directory, max_bytes, max_nodes, seconds, arithmetic_state):
    global _WORKER, _EVENT_PATH
    _WORKER = True
    directory = Path(directory)
    _EVENT_PATH = directory/'events.jsonl'
    try:
        if not os.environ.get('SRP_REGIONAL_JOB'):
            os.setsid()
            (directory/'session-ready').write_text(str(os.getpid()))
        # Parent wall/RSS monitoring is authoritative, including native code.
        resource.setrlimit(resource.RLIMIT_CPU,(max(1,math.ceil(seconds)+1),max(2,math.ceil(seconds)+2)))
        resource.setrlimit(resource.RLIMIT_FSIZE,(max(max_bytes,MAX_EVENT_BYTES),)*2)
        answer = work(*args, **kwargs)
        if answer is not None and isinstance(answer,dict) and answer.get('status') in ('finite','empty'):
            try:require_complete(answer,'Optional exact strategy result')
            except Undecided as error:
                _json_write(directory/'result.json',dict(kind='contract_error',reason=str(error)),max_bytes)
                return
        elif answer is not None:
            answer = None  # An optional unsupported/unknown result is not a bank.
        # One shared DAG makes transferred radical-cache keys identical to the
        # expressions appearing in the returned coordinates.
        packet=dict(answer=answer,field=_export_field(arithmetic_state,answer))
        payload = dict(kind='result', value=_pack(packet,max_nodes))
        temporary = directory/'result.tmp'
        _json_write(temporary,payload,max_bytes)
        temporary.replace(directory/'result.json')
    except BaseException as error:
        try:_event(dict(type='worker_failure',error=type(error).__name__,reason=str(error)[:2048]))
        except BaseException:pass


def _stop(process, directory):
    # The child owns this new session. Never target the parent's process group.
    if (Path(directory)/'session-ready').exists():
        try:os.killpg(process.pid,signal.SIGKILL)
        except ProcessLookupError:pass
    if process.is_alive():
        process.kill()
    process.join(timeout=1.0)


def run_optional(work, args=(), kwargs=None, *, progress=None, timeout=None,
                 max_rss_bytes=MAX_RSS_BYTES, max_result_bytes=MAX_RESULT_BYTES,
                 max_nodes=MAX_RESULT_NODES, arithmetic_state=None):
    """Return one complete bank or None; hard failure never consumes input."""
    if _WORKER:
        return work(*args,**dict(kwargs or {}))
    if _SCOPE.get() is None:
        with budget_scope():
            return run_optional(work,args,kwargs,progress=progress,timeout=timeout,
                max_rss_bytes=max_rss_bytes,max_result_bytes=max_result_bytes,max_nodes=max_nodes,
                arithmetic_state=arithmetic_state)
    allowance = remaining_seconds()
    if timeout is not None:allowance=min(allowance,max(0.0,float(timeout)))
    if allowance<=0 or os.name!='posix' or sys.platform not in ('darwin','linux'):
        return None
    started=time.monotonic();attempted=set();completed=set();failure=None;answer=None
    allowances={}
    process=None;offset=0;pending=b''
    def read_events(directory):
        nonlocal offset,pending
        path=Path(directory)/'events.jsonl'
        if not path.exists():return
        size=path.stat().st_size
        if size>MAX_EVENT_BYTES:raise _Limit('Optional event size allowance exhausted')
        with path.open('rb') as stream:
            stream.seek(offset);chunk=stream.read(MAX_EVENT_BYTES-offset+1)
        offset+=len(chunk);pending+=chunk
        lines=pending.split(b'\n');pending=lines.pop()
        for line in lines:
            event=json.loads(line)
            if event['type']=='metric_begin':
                attempted.add(event['key'])
                if event.get('allowance') is not None: allowances[event['key']]=event['allowance']
            elif event['type']=='metric_complete':
                _cache_put(event['key'],event['result']);completed.add(event['key'])
            elif event['type']=='progress' and progress is not None:
                progress(event['event'],**event['payload'])
    try:
        with tempfile.TemporaryDirectory(prefix='srp-optional-') as directory:
            context=mp.get_context('fork')
            process=context.Process(target=_worker_entry,
                args=(work,tuple(args),dict(kwargs or {}),directory,max_result_bytes,max_nodes,allowance,
                      arithmetic_state))
            process.start()
            try:
                while process.is_alive():
                    read_events(directory)
                    if time.monotonic()-started>=allowance:
                        failure='optional time allowance exhausted';break
                    resident=_resident_bytes(process.pid)
                    if resident is not None and resident>max_rss_bytes:
                        failure='optional memory allowance exhausted';break
                    process.join(timeout=min(_POLL_SECONDS,max(0.,allowance-(time.monotonic()-started))))
                if failure is None:
                    process.join(timeout=0)
                    read_events(directory)
                    path=Path(directory)/'result.json'
                    if process.exitcode!=0 or not path.exists():
                        failure='optional worker did not return a complete result'
                    elif path.stat().st_size>max_result_bytes:
                        failure='optional result allowance exhausted'
                    else:
                        payload=json.loads(path.read_bytes())
                        if payload.get('kind')=='contract_error':
                            raise Undecided(payload['reason'])
                        if payload.get('kind')!='result':raise ValueError('Invalid optional worker response')
                        packet=_unpack(payload['value'],max_nodes)
                        answer=packet['answer']
                        if answer is not None:require_complete(answer,'Received optional exact strategy result')
            finally:
                _stop(process,directory)
                read_events(directory)
            if answer is not None:_admit_field(arithmetic_state,packet['field'])
    except (KeyboardInterrupt,SystemExit,Undecided):
        raise
    except (OSError,RuntimeError,MemoryError,ValueError,TypeError,KeyError,IndexError,RecursionError,_Limit) as error:
        failure=f'optional worker protocol unavailable: {type(error).__name__}'
        answer=None
    finally:
        _SCOPE.get().spent+=time.monotonic()-started
        if failure is not None and not attempted:
            # Recognition or encoding can fail before any metric is named.
            # Suppress reentry of that unidentified expensive work during this
            # continuation while leaving the ordinary required solver intact.
            _SCOPE.get().spent=max(_SCOPE.get().spent,_SCOPE.get().seconds)
        # A clean unsupported return is also an unproductive optional metric.
        # This cache lasts for this process only and affects strategy ordering,
        # never the required solver's equations, branches or exclusions.
        _FAILED_METRICS.update(attempted-completed)
        for key in attempted-completed:
            if key in allowances:
                _FAILED_ALLOWANCES[key]=max(_FAILED_ALLOWANCES.get(key,0),allowances[key])
        if process is not None:
            process.close()
    if failure and progress is not None:
        progress('optional strategy fallback',reason=failure,seconds=time.monotonic()-started,
                 unfinished_metrics=len(attempted-completed))
    return answer


def _dispatch(kind, points, faces, ids, arithmetic):
    if kind=='belt':
        from .belt_islands import extend
        return extend(points,faces,ids,arithmetic,progress=_progress)
    if kind=='circle':
        from .circle_chain import _try_circle_chain_impl
        return _try_circle_chain_impl(points,faces,ids,arithmetic,progress=_progress)
    raise ValueError('Unknown optional strategy: '+str(kind))


def bounded_call(kind, points, faces, ids, arithmetic=None, progress=None):
    """Bound the whole optional belt/circle strategy, including output work."""
    if kind not in ('belt','circle'):raise ValueError('Unknown optional strategy: '+str(kind))
    if len(points)<6 or not any(len(face) in (4,5) for face in faces):
        return None
    return run_optional(_dispatch,(kind,points,faces,ids,arithmetic),progress=progress,
                        arithmetic_state=arithmetic)
