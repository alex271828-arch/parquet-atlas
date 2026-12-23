"""Race alternative complete parent exclusions under one wall/memory budget.

Each lane owns a disjoint subsequence of proposals, not a subset of the roots
of any proposal. Only a complete empty parent bank wins. A finite frontier,
partial bank, error or timeout cannot cancel another lane or exclude a parent.
Workers use the existing bounded inert protocol and own separate sessions.
"""
import json
import math
import os
from pathlib import Path
import tempfile
import time

from . import optional_work as ow
from .result_contracts import require_complete

# Root contexts and exhaustive descendant certificates are inert containers,
# often larger than native coordinate banks. Keep a separate bounded envelope.
MAX_EXCLUSION_NODES = 2_000_000
MAX_EXCLUSION_BYTES = 64 * 1024**2


def run_empty_race(work, args=(), kwargs=None, *, progress=None, timeout=300., lanes=2):
    if os.environ.get('SRP_REGIONAL_JOB'):
        lanes=1
    if lanes not in (1, 2):
        raise ValueError('The optional race supports one or two owned workers')
    if ow._WORKER:
        raise ValueError('An optional race must be owned by the main solver')
    if ow._SCOPE.get() is None:
        with ow.budget_scope():
            return run_empty_race(work,args,kwargs,progress=progress,timeout=timeout,lanes=lanes)
    allowance=min(ow.remaining_seconds(),float(timeout))
    if not math.isfinite(allowance) or allowance <= 0 or os.name != 'posix':
        return None
    started=time.monotonic()
    jobs=[]
    winner=None
    def emit(event, **data):
        if progress is not None:
            progress(event, **data)
    def events(job):
        path=job['directory']/'events.jsonl'
        if not path.exists():
            return
        if path.stat().st_size > ow.MAX_EVENT_BYTES:
            raise ValueError('Alternative event size limit')
        with path.open('rb') as f:
            f.seek(job['offset']);chunk=f.read(ow.MAX_EVENT_BYTES-job['offset']+1)
        job['offset']+=len(chunk)
        lines=(job['pending']+chunk).split(b'\n');job['pending']=lines.pop()
        for line in lines:
            e=json.loads(line)
            if e['type']=='metric_begin':
                job['attempted'][e['key']]=e.get('allowance')
            elif e['type']=='metric_complete':
                ow._cache_put(e['key'],e['result']);job['completed'].add(e['key'])
            elif e['type']=='progress':
                emit(e['event'],**dict(e['payload'],search_lane=job['lane']))
            elif e['type']=='worker_failure':
                emit('dependent alternative worker failure',lane=job['lane'],reason=e.get('reason'))
    try:
        with tempfile.TemporaryDirectory(prefix='srp-alternatives-') as folder:
            try:
                for lane in range(lanes):
                    directory=Path(folder)/str(lane);directory.mkdir()
                    process=ow.mp.get_context('fork').Process(target=ow._worker_entry,
                        args=(work,tuple(args),dict(kwargs or {},lane=lane,lanes=lanes),
                              directory,MAX_EXCLUSION_BYTES,MAX_EXCLUSION_NODES,allowance,None))
                    job=dict(process=process,directory=directory,lane=lane,offset=0,pending=b'',
                             attempted={},completed=set(),active=True)
                    process.start();jobs.append(job)
                emit('dependent alternatives started',lanes=lanes,allowance_seconds=allowance)
                while any(j['active'] for j in jobs) and time.monotonic()-started<allowance:
                    total_rss=0
                    for job in jobs:
                        if not job['active']:continue
                        p=job['process']
                        try:
                            events(job)
                            if p.is_alive():
                                total_rss+=ow._resident_bytes(p.pid) or 0
                                continue
                            p.join(timeout=0)
                            path=job['directory']/'result.json'
                            if p.exitcode!=0 or not path.exists():
                                raise ValueError('Alternative worker returned no result')
                            if path.stat().st_size>MAX_EXCLUSION_BYTES:
                                raise ValueError('Alternative result size limit')
                            packet=json.loads(path.read_bytes())
                            if packet.get('kind')!='result':
                                raise ValueError(packet.get('reason','Invalid alternative response'))
                            answer=ow._unpack(packet['value'],MAX_EXCLUSION_NODES)['answer']
                            if answer is not None:
                                require_complete(answer,'Alternative parent exclusion')
                                if answer.get('status')!='empty' or answer.get('poses')!=[]:
                                    raise ValueError('Alternative did not exclude the complete parent')
                                winner=answer
                                emit('dependent alternative accepted',lane=job['lane'],
                                     seconds=time.monotonic()-started)
                                break
                        except (Exception,) as error:
                            emit('dependent alternative fallback',lane=job['lane'],reason=str(error)[:2048])
                        job['active']=False
                        ow._stop(p,job['directory'])
                    if winner is not None:break
                    if total_rss>ow.MAX_RSS_BYTES:
                        emit('dependent alternatives fallback',reason='Aggregate memory allowance exhausted')
                        break
                    time.sleep(min(ow._POLL_SECONDS,max(0.,allowance-(time.monotonic()-started))))
                if winner is None:
                    emit('dependent alternatives incomplete',seconds=time.monotonic()-started)
            finally:
                for job in jobs:
                    ow._stop(job['process'],job['directory'])
                    try:events(job)
                    except (Exception,):pass  # Truncated progress is never mathematical evidence.
                    unfinished=set(job['attempted'])-job['completed']
                    ow._FAILED_METRICS.update(unfinished)
                    for key in unfinished:
                        value=job['attempted'][key]
                        if value is not None:
                            ow._FAILED_ALLOWANCES[key]=max(ow._FAILED_ALLOWANCES.get(key,0),value)
                    job['process'].close()
    finally:
        # Concurrent workers share elapsed time, not the sum of their runtimes.
        ow._SCOPE.get().spent+=time.monotonic()-started
    return winner
