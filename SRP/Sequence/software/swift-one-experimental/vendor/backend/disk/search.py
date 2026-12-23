"""Select charts on a common interval pilot; exhaust the winning complete fold torus."""
import argparse,hashlib,json,os,sys
from pathlib import Path
from time import monotonic
from fractions import Fraction
from itertools import product,combinations
import numpy as np
from flint import ctx
from plans import complete_plans,twofold_schedules,score,signature,V1,HERE,api
from compile import register,library,Unsupported
from rank import witness
sys.path.insert(0, str(V1))
from completion_eligibility import completion_eligible
from conditioning_probe import consider as consider_conditioning, retained_hold
def digest(b):return hashlib.sha256(b).hexdigest()
def words(rows):
    return int(np.array([x.bit_count() for x in range(256)],np.uint8)[rows[:,4].copy().view(np.uint8)].sum())
def sample(d,points):
    den=2**d;N=4*den**2
    flat=np.arange(N) if points>=N else np.random.default_rng(751).choice(N,size=points,replace=False)
    return np.array([[(j//(2*den**2))%2,(j//den**2)%2,(j//den)%den,j%den,0] for j in flat],np.uint64)
def whole_plans(fs):
    labs,f,stars=api.normalize(fs);g=api.Geometry(f,stars,True)
    for sched in twofold_schedules(g,18):
        yield dict(face_ids=list(range(len(f))),disk_vertices=list(range(g.n)),disk_to_input_labels=labs,disk_faces=f,
                   schedule=sched,extension=[],whole_body_faces=fs),g,stars


def circuit(plan):
    labels,faces,stars=api.normalize(plan['whole_body_faces'])
    vertices,disk,links=api.self_contained(faces,stars,plan['face_ids'])
    if disk!=plan['disk_faces'] or [labels[v] for v in vertices]!=plan['disk_to_input_labels']:
        raise ValueError('Disk chart is not bound to this input')
    metric=api.disk_model(disk,links,plan['schedule'])
    closing=api.shortest(metric)
    if closing is None:return None
    closing['input_labeled_pairs']=[[plan['disk_to_input_labels'][a],plan['disk_to_input_labels'][b]] for a,b in (v['pair'] for v in closing['conditions'])]
    result=dict(reconstruction=metric,selected_closures=closing)
    closing['regular_sheet_rank_witness']=witness(result)
    return result

def plans(fs,max_faces,count):
    cc=list(complete_plans(fs,max_faces))+list(whole_plans(fs))
    candidates=[];seen=set()
    for s,g,links in cc:
        available=set(g.dist)
        if any(sum(tuple(sorted(p)) in available for p in combinations(r['anchors'],2))<2
               for r in s['schedule']['witness']['steps'] if r['op']=='three_spheres'):continue
        cs,_=score(s,g)
        if cs[0]>=100:continue
        valid=(cs,signature(s),s['schedule']['face'],tuple(s['face_ids']),s)
        candidates.append(valid)
    candidates.sort(key=lambda row:row[:-1])
    out=[]
    # Select different axes, body/disk, and pinned face types; scoring is not exclusion.
    classes={}
    for rank,axes,base,ids,q in candidates:
        k=(len(ids)==len(fs),tuple(sorted(axes)),tuple(sorted(set(q['disk_to_input_labels']))))
        if k in seen:continue
        seen.add(k)
        gkey=(len(ids)==len(fs),len(ids),rank[0],rank[1])
        classes.setdefault(gkey,[]).append((rank,axes,base,ids,q))
    while len(out)<count and classes:
        for key in list(classes):
            bucket=classes[key];out.append(bucket.pop(0))
            if not bucket:del classes[key]
            if len(out)>=count:break
    return out,len(cc)
from fallback_policy import screen, repair as repair_fallback, settings as fallback_settings, identity as fallback_identity, needs_repair, STRONG_INNER_DEPTH
PARTNER_BUDGET = 8.0


def strong_growth(levels):
    """Compare three transitions ending at a complete strongest-contractor level."""
    tail=levels[-4:]
    if len(tail)!=4 or any(h.get('untested_children') or h.get('inner_depth')!=STRONG_INNER_DEPTH for h in tail):
        return None
    if any(b['depth']!=a['depth']+1 for a,b in zip(tail,tail[1:])):
        return None
    return (tail[-1]['cells']/max(1,tail[0]['cells']))**(1/3)


def worker_grant(out):
    """A supervisor can increase this chart's pool without restarting its partition."""
    path=os.environ.get('SRP_NATIVE_GRANT')
    if path is None:return None
    path=Path(path)
    if path.parent!=out or not path.is_file():return None
    row=json.loads(path.read_bytes())
    token=os.environ.get('SRP_NATIVE_TOKEN')
    if not token or row.get('token')!=token:return None
    return min(int(os.environ['SRP_NATIVE_MAX']),max(1,int(row['workers'])))

def search(a, wider=False):
    start=monotonic();raw=a.input.read_bytes();fs=json.loads(raw)['faces'];a.out.mkdir(exist_ok=True,parents=True)
    if retained_hold(a.out,digest(raw)) is not None:
        print('OPEN: saved frontier retained for an alternate construction (conditioning hold).',flush=True)
        return
    vertex_map=face_map=None
    if getattr(a,'canonical_order',False):
        from canonical import canonicalize
        fs,vertex_map,face_map=canonicalize(fs)
        mapping={'input_sha256':digest(raw),'canonical_faces_sha256':digest(json.dumps(fs,separators=(',',':')).encode()),
                 'canonical_to_input_vertex':vertex_map,'canonical_to_input_face':face_map}
        receipt=a.out/'chart-indices.json'
        if receipt.exists():
            if json.loads(receipt.read_bytes())!=mapping:raise ValueError('Physical chart index map changed')
        else:
            temp=receipt.with_suffix('.tmp');temp.write_text(json.dumps(mapping,indent=2)+'\n');temp.replace(receipt)
    lib,implementation_key=library(getattr(a,'shared_native',None) or a.out/'native');hist=[];prior_wall=0
    from checkpoint_compatibility import default_native_checkpoint_key
    key=default_native_checkpoint_key(implementation_key)
    explicit=getattr(a,'candidate',None)
    companion_picker=getattr(a,'companion_picker',None)
    if (a.out/'run.json').exists():
        if not a.resume:raise ValueError('Use --resume only on this run, or a fresh directory')
        old=json.loads((a.out/'run.json').read_bytes())
        if old['faces_sha256']!=digest(raw):raise ValueError('Different disk input')
        key=default_native_checkpoint_key(implementation_key,old['kernel_sha256'])
        planraw=(a.out/'plan.json').read_bytes()
        if digest(planraw)!=old['plan_sha256']:raise ValueError('Changed schedule')
        plan=json.loads(planraw)
        with ctx.workprec(160):i,bits=register(lib,plan,tracked=0 if wider else 6)
        frontier=a.out/old['frontier']
        if old['frontier_sha256']!=digest(frontier.read_bytes()):raise ValueError('Wrong frontier')
        with np.load(frontier) as d:rows=d['rows']
        hist=old['history'];prior_wall=old['elapsed']
        last=hist[-1]
        if (len(rows)!=last['cells'] or words(rows)!=last['words'] or
            not 0<=last.get('untested_children',0)<=len(rows) or
            old['global_search_complete']!=(len(rows)==0)):
            raise ValueError('Physical frontier does not match its checkpoint')
    else:
        if explicit:
            plan=json.loads(explicit.read_bytes())
            if plan['whole_body_faces']!=fs:raise ValueError('Equation construction belongs to another input')
            with ctx.workprec(160):i,bits=register(lib,plan,tracked=0,record_equations=True)
            equations=plan['closing_distances']
            geometry=dict(residual='For each row, squared tip distance minus (sin(pi*gap/polygon)/sin(pi/polygon))².',
                          selected_closures=dict(conditions=equations,input_labeled_pairs=[r['pair'] for r in equations]),
                          further_tests='All compiled regular-face, feasible-sphere and proper-embedding constraints.')
            selection=dict(faces_sha256=digest(raw),kernel_sha256=key,proposal_sha256=digest(explicit.read_bytes()),
                           scope='Pilot chose this necessary construction. Coverage starts with all four full-circle charts.')
            (a.out/'selection.json').write_text(json.dumps(selection,indent=2))
        elif wider:
            from deep import choose
            with ctx.workprec(160):
                chosen=choose(fs,lib,a.workers,screen,register,circuit,Unsupported)
            if chosen is None:
                marker=dict(status='unsupported',global_search_complete=False,faces_sha256=digest(raw),
                            reason='No supported wider minimal disk with two fold variables.')
                temp=a.out/'unsupported.tmp';temp.write_text(json.dumps(marker,indent=2));temp.replace(a.out/'unsupported.json')
                return marker
            i,bits,plan,geometry,out=chosen
            out.update(faces_sha256=digest(raw),kernel_sha256=key,planning_seconds=monotonic()-start)
            (a.out/'selection.json').write_text(json.dumps(out,indent=2))
            print('SELECTED wider disk',len(plan['face_ids']),signature(plan),round(out['planning_seconds'],2),flush=True)
        else:
            cand,all_count=plans(fs,a.max_faces,a.candidates)
            pilot=sample(a.pilot_depth,a.pilot_points);table=[]
            with ctx.workprec(160):
                for ix,(cost,axes,base,ids,p) in enumerate(cand):
                    geometry=circuit(p)
                    if geometry is None:continue
                    try:i,bits=register(lib,p)
                    except Unsupported:continue
                    u=pilot.copy();u[:,4]=(1<<(1<<bits))-1;before=words(u);t=monotonic();screen(lib,i,u,a.pilot_depth,a.workers);elapsed=monotonic()-t
                    after=words(u);area=int(np.sum(u[:,4]!=0))
                    table.append((after/before,area/len(u),elapsed,ix,i,bits,p,geometry))
            if not table:
                # A failed compiler/geometry match is not an excluded parameter cell.
                marker=dict(status='unsupported',global_search_complete=False,faces_sha256=digest(raw),
                            reason='None of the shortlisted schedules compiled to two supported closing constraints.')
                temp=a.out/'unsupported.tmp';temp.write_text(json.dumps(marker,indent=2));temp.replace(a.out/'unsupported.json')
                return marker
            table.sort(key=lambda x:(int(x[0]*len(pilot)),x[7]['selected_closures']['regular_sheet_rank_witness'] is None,x[0],x[1],x[3]));best=table[0]
            out=dict(scope='Sample cells are used to rank exact signed charts only. Every accepted search starts from all circles and signs.',
                     faces_sha256=digest(raw),kernel_sha256=key,program_candidates=all_count,compiled_pilots=len(table),
                     pilot_depth=a.pilot_depth,pilot_points=len(pilot),planning_seconds=monotonic()-start,
                     results=[dict(signed=x[0],area=x[1],seconds=x[2],folds=signature(x[6]),candidate=x[3],disk_size=len(x[6]['face_ids']),local_rank_witness=x[7]['selected_closures']['regular_sheet_rank_witness'] is not None) for x in table])
            (a.out/'selection.json').write_text(json.dumps(out,indent=2));print('SELECTED',out['program_candidates'],len(table),out['results'][:3],round(out['planning_seconds'],2),flush=True)
            (_,_,_,ix,i,bits,plan,geometry)=best
        if vertex_map is not None:
            plan['input_disk_faces']=[face_map[j] for j in plan['face_ids']]
            plan['input_fold_axes']=[[vertex_map[v] for v in axis] for axis in signature(plan)]
            plan['index_map']='chart-indices.json'
            plan['input_third_fold_sites']=[
                dict(edge=[vertex_map[v] for v in site['edge']],tips=[vertex_map[v] for v in site['tips']],
                     faces=[face_map[f] for f in site['faces']],lift=site['lift'])
                for site in plan.get('third_fold_sites',())]
            condition=geometry['selected_closures']
            condition['normalized_input_pairs']=[[vertex_map[v] for v in pair] for pair in condition['input_labeled_pairs']]
        plan['priority_closures']=geometry['selected_closures']
        (a.out/'plan.json').write_text(json.dumps(plan,indent=2))
        (a.out/'equations.json').write_text(json.dumps(geometry,separators=(',',':')))

        mask=(1<<(1<<bits))-1
        rows=np.array([[x,y,0,0,mask] for x,y in product(range(2),repeat=2)],np.uint64)
    if not 0<a.depth<29 or a.max_rows<1 or a.workers<1 or a.seconds<0:raise ValueError('Invalid fold search limits')
    sources=['search.py','plans.py','compile.py','kernel.cpp','rank.py','../completion_eligibility.py','fallback_policy.py']+(['deep.py','companion.py'] if wider else [])
    if explicit:sources+=['reconstruct.py']
    if companion_picker:sources+=['focus.py','priority.py','catalogue.py']
    from checkpoint_compatibility import disk_driver_identity
    source_key=disk_driver_identity(sources,digest(b''.join((HERE/f).read_bytes() for f in sources)))
    if hist and old.get('driver_sha256')!=source_key:raise ValueError('Disk search program changed')
    partner=None
    receipts={}
    if wider:
        from companion import choose as choose_partner, compatible
        if hist:
            receipts=old.get('companion_receipts',{})
            for filename,checksum in receipts.items():
                if digest((a.out/filename).read_bytes())!=checksum:
                    raise ValueError('Changed companion construction')
            if receipts:
                last_file=max(receipts,key=lambda name:int(name.split('-')[1].split('.')[0]))
                other=json.loads((a.out/last_file).read_bytes())['plan']
                if other is not None:
                    if other['whole_body_faces']!=fs:raise ValueError('Companion belongs to another input')
                    with ctx.workprec(160):pid,_=register(lib,other,tracked=0)
                    partner=(pid,signature(other))
    stat=monotonic()
    policy=fallback_identity()
    applied_policy=old.get('fallback_policy') if hist else policy
    fallback_recheck=old.get('fallback_recheck') if hist else None
    frontier_generation=old.get('frontier_generation',0) if hist else 0
    def checkpoint(rows,d):
        nonlocal frontier_generation
        frontier_generation+=1
        partial=f"-checked-{hist[-1]['checked_cells']}" if hist[-1].get('untested_children') else ''
        # A same-depth policy recheck must not replace the frontier named by
        # the old ledger before the new ledger has been atomically committed.
        fn=a.out/f'depth-{d}{partial}-v236-{frontier_generation}.npz';tmp=a.out/'.write.npz';np.savez_compressed(tmp,rows=rows);tmp.replace(fn)
        frontier_hash=digest(fn.read_bytes())
        hist[-1].update(frontier=fn.name,frontier_sha256=frontier_hash)
        rep=dict(faces_sha256=digest(raw),plan_sha256=digest((a.out/'plan.json').read_bytes()),kernel_sha256=key,
                 implementation_kernel_sha256=implementation_key,
                 driver_sha256=source_key,fallback_policy=applied_policy,fallback_recheck=fallback_recheck,
                 frontier_generation=frontier_generation,
                 implementation_fallback_policy=policy,companion_receipts=receipts,history=hist,source='Both complete signed physical fold circles; further sphere signs are existentially covered.',
                 selection_sha256=digest((a.out/'selection.json').read_bytes()),equations_sha256=digest((a.out/'equations.json').read_bytes()),
                 frontier_sha256=frontier_hash,frontier=fn.name,status='absent' if not len(rows) else 'open',
                 global_search_complete=not len(rows),elapsed=prior_wall+monotonic()-start)
        tmp=a.out/'.run.json';tmp.write_text(json.dumps(rep,indent=2));tmp.replace(a.out/'run.json')
        marker=os.environ.get('SRP_COMPLETION_MARKER')
        if (marker and wider and d>=20 and
                completion_eligible(plan, hist[-1], len({v for f in fs for v in f}))):
            Path(marker).touch()

    if not hist:
        hist.append(dict(depth=0,words=words(rows),cells=4,offered=words(rows),seconds=0.,open_area='1',open_signed='1'))
        checkpoint(rows,0)
    if rows.size and applied_policy!=policy:
        # Revisit only the retained, already-tested part at its saved depth.
        # The unchecked tail remains in its original order for ordinary resume.
        # A cursor in the compacted frontier avoids repeating completed work.
        level=hist[-1];depth=level['depth'];pending=level.get('untested_children',0)
        if not fallback_recheck or fallback_recheck.get('policy')!=policy:
            fallback_recheck=dict(policy=policy,cursor=0,offered=len(rows)-pending,
                                  checked=0,excluded=0,seconds=0.,
                                  source_frontier=old['frontier'],source_frontier_sha256=old['frontier_sha256'],
                                  source_level=dict(level))
        while fallback_recheck['cursor']<len(rows)-pending:
            begin=fallback_recheck['cursor'];end=min(begin+256,len(rows)-pending)
            tick=monotonic();chunk=rows[begin:end].copy();initial=chunk[:,4].copy()
            screen(lib,i,chunk,depth,a.workers)
            keep=chunk[chunk[:,4]!=0].copy()
            if len(keep):repair_fallback(lib,i,keep,depth,a.workers)
            keep=keep[keep[:,4]!=0]
            if np.any(chunk[:,4]&~initial):raise ArithmeticError('Fallback introduced branch bits')
            rows=np.concatenate((rows[:begin],keep,rows[end:]))
            fallback_recheck.update(cursor=begin+len(keep),checked=fallback_recheck['checked']+end-begin,
                excluded=fallback_recheck['excluded']+end-begin-len(keep),
                seconds=fallback_recheck['seconds']+monotonic()-tick)
            level.update(cells=len(rows),words=words(rows),
                         open_area=str(Fraction(len(rows),4*4**depth)),
                         open_signed=str(Fraction(words(rows),4*(1<<bits)*4**depth)))
            checkpoint(rows,depth)
            if a.seconds and monotonic()-stat>=a.seconds and fallback_recheck['cursor']<len(rows)-pending:
                return
        applied_policy=policy;fallback_recheck['complete']=True
        checkpoint(rows,depth)
    elif not rows.size:
        # Completed evidence is reusable as-is and must remain byte-identical.
        return
    check_grant=bool(os.environ.get('SRP_NATIVE_GRANT')) and wider
    while len(rows):
        if consider_conditioning(a.out,digest(raw),plan,rows,hist,bits) is not None:
            print('OPEN: unresolved geometric denominator; saved frontier retained for an alternate construction.',flush=True)
            return
        if check_grant:
            granted=worker_grant(a.out)
            if granted is not None:
                a.workers=granted;check_grant=False
        last=hist[-1]
        d=last['depth']
        pending=last.get('untested_children',0)
        if pending:
            # Kept checked children precede the unchecked tail in the saved array.
            # Resume that tail at the same depth before enforcing a frontier cap.
            if d>a.depth:break
            new=rows;offset=len(rows)-pending
            offered=last['offered'];checked=last['checked_cells'];elapsed=last['seconds']
        else:
            if d>=a.depth or len(rows)>a.max_rows:break
            d+=1;offered=4*words(rows)
            new=np.repeat(rows,4,axis=0)
            new[:,2:4]=2*new[:,2:4]+np.tile(np.array([[0,0],[0,1],[1,0],[1,1]],np.uint64),(len(rows),1))
            if words(new)!=offered or len(new)!=4*len(rows):raise ArithmeticError('Invalid dyadic partition')
            offset=checked=0;elapsed=0.
        height_depth=fallback_settings(d,offered)['height_depth']
        pre_tested=last.get('companion_pretested',0) if pending else 0
        pre_excluded=last.get('companion_preexcluded',0) if pending else 0
        t=monotonic();batch=512*a.workers;visited=0
        for k in range(offset,len(new),batch):
            if visited and a.seconds and monotonic()-stat>=a.seconds:break
            z=new[k:k+batch];initial=z[:,4].copy()
            if partner is None:
                screen(lib,i,z,d,a.workers,offered=offered)
            else:
                # This ordinary construction is cheaper than a third-angle
                # search. Test its survivors with the primary construction.
                keep=compatible(lib,partner[0],signature(plan),partner[1],z,d,a.workers,screen)
                pre_tested+=len(z);pre_excluded+=len(z)-np.count_nonzero(keep)
                survivors=z[keep]
                if len(survivors):screen(lib,i,survivors,d,a.workers,offered=offered)
                z[:,4]=0;z[keep,4]=survivors[:,4]
            if np.any(z[:,4]&~initial):raise ArithmeticError('Branch bits introduced')
            visited+=len(z)
        rows=new[new[:,4]!=0]
        azimuth_tested=0
        if visited+offset==len(new) and needs_repair(d,len(rows)):
            # Run an independent necessary test on the surviving rectangles.
            # It uses just the two original angles plus the free azimuth.
            azimuth_tested=len(rows)
            repair_fallback(lib,i,rows,d,a.workers)
            rows=rows[rows[:,4]!=0]
        after_azimuth=len(rows)
        partner_tested=0
        if companion_picker:
            prior=[h for h in hist if not h.get('untested_children') and h['depth']<d]
            current=dict(depth=d,cells=len(rows),inner_depth=height_depth if d>=8 else 0,
                         untested_children=len(new)-offset-visited)
            growth=strong_growth(prior+[current])
            # Compare the expected cost of three more local levels with the
            # capped cost of nominating another chart. At the final supported
            # depth there is no cheaper next local level to prefer.
            local_seconds=elapsed+monotonic()-t
            per_child=local_seconds/max(1,checked+visited)
            forecast=(4*len(rows)*per_child*(1+growth+growth**2)) if growth is not None else 0.
            due=not receipts or d>=max(int(n.split('-')[1].split('.')[0]) for n in receipts)+4
            nominate=due and growth is not None and (
                d==28 or ((growth>=.9 or (d>=24 and growth>=.7)) and forecast>=PARTNER_BUDGET))
        else:
            nominate=not explicit and d in (10,18,24)
        if wider and nominate and len(rows) and visited+offset==len(new):
            with ctx.workprec(160):
                if companion_picker:
                    other,pid,stats=companion_picker(fs,plan,lib,rows,d,a.workers,screen,
                                                    seconds=PARTNER_BUDGET)
                else:
                    other,pid,stats=choose_partner(fs,plan,lib,rows,d,a.workers,screen)
            if other is None and companion_picker and partner is not None:
                # The sample has already passed the previous companion. A
                # failed replacement pilot gives no reason to discard it.
                previous=max(receipts,key=lambda name:int(name.split('-')[1].split('.')[0]))
                other=json.loads((a.out/previous).read_bytes())['plan']
                pid=partner[0]
                stats['retained_previous']=previous
            filename=f'companion-{d}.json'
            receipt=a.out/filename
            record=dict(input_sha256=digest(raw),source_plan_sha256=digest((a.out/'plan.json').read_bytes()),
                        selection=stats,plan=other)
            temp=receipt.with_suffix('.tmp');temp.write_text(json.dumps(record,indent=2));temp.replace(receipt)
            receipts[filename]=digest(receipt.read_bytes())
            partner=(pid,signature(other)) if other is not None else None
            if partner is not None:
                partner_tested=len(rows)
                keep=compatible(lib,partner[0],signature(plan),partner[1],rows,d,a.workers,screen)
                rows=rows[keep]
        after_partner=len(rows)
        rechart=None
        if explicit and 0<len(rows)<=4096 and d>=12 and visited+offset==len(new):
            ancestor=rows[:,:4].copy();ancestor[:,2:4] >>= max(0,d-8)
            clustered=len(np.unique(ancestor,axis=0))<=8
            prior=[h for h in hist if not h.get('untested_children') and h['depth']<d]
            ref=prior[max(0,len(prior)-3)]
            growth=(len(rows)/max(1,ref['cells']))**(1/max(1,d-ref['depth']))
            if clustered or growth>=.9:
                from reconstruct import contract
                remaining,decision=contract(plan,rows,d,max_hulls=48,max_nodes=256,seconds=2)
                if decision['excluded']:
                    # Bind a reconstructable copy of the offered rows to the
                    # tested closed hulls; no unchecked hull is removed.
                    bank=a.out/f'rechart-input-{d}.npz';tmp=a.out/'.rechart.npz'
                    np.savez_compressed(tmp,rows=rows);tmp.replace(bank)
                    decision.update(input_sha256=digest(raw),plan_sha256=digest((a.out/'plan.json').read_bytes()),
                                    input_frontier=bank.name,frontier_sha256=digest(bank.read_bytes()))
                    record=a.out/f'rechart-{d}.json';tmp=record.with_suffix('.tmp')
                    tmp.write_text(json.dumps(decision,indent=2));tmp.replace(record)
                    rechart=dict(file=record.name,sha256=digest(record.read_bytes()),excluded=decision['excluded'])
                rows=remaining
        w=words(rows);end=monotonic()
        entry=dict(depth=d,words=w,cells=len(rows),offered=offered,checked_cells=checked+visited,
                   untested_children=len(new)-offset-visited,seconds=elapsed+end-t,
                   open_area=str(Fraction(len(rows),4*4**d)),open_signed=str(Fraction(w,4*(1<<bits)*4**d)))
        if wider and d>=8:
            entry.update(workers=a.workers,inner_depth=height_depth,azimuth_tested=azimuth_tested,
                         azimuth_excluded=azimuth_tested-after_azimuth if azimuth_tested else 0,
                         companion_pretested=int(pre_tested),companion_preexcluded=int(pre_excluded),
                         companion_tested=partner_tested,companion_excluded=partner_tested-after_partner if partner_tested else 0)
        if rechart:entry['reconstruction']=rechart
        if pending:hist[-1]=entry
        else:hist.append(entry)
        checkpoint(rows,d)
        print(d,len(rows),w,round(end-t,2),flush=True)
        if a.seconds and end-stat>=a.seconds:break
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--max-faces',type=int,default=21);ap.add_argument('--candidates',type=int,default=24)
    ap.add_argument('--pilot-depth',type=int,default=6);ap.add_argument('--pilot-points',type=int,default=96);ap.add_argument('--depth',type=int,default=11)
    ap.add_argument('--workers',type=int,default=2);ap.add_argument('--seconds',type=float,default=60);ap.add_argument('--max-rows',type=int,default=100000)
    ap.add_argument('--canonical-order',action='store_true')
    ap.add_argument('--resume',action='store_true');ap.add_argument('--wider',action='store_true');args=ap.parse_args();search(args,wider=args.wider)
