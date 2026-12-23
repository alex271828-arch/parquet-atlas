"""Inexpensive completion consistency checks, never certificate replays."""
import hashlib
import json
from pathlib import Path


def prior_parameter_bound(state,out):
    """Bind prior accepted bodies to all immutable retained producer attempts."""
    prior=state.get('prior_parameter')
    if prior is None:return True
    root=(Path(out)/'parameter').resolve();records=prior.get('artifacts')
    if not isinstance(records,list)or not records:return False
    names=set()
    for record in records:
        path=Path(record['path']);name=str(path)
        if path.is_absolute()or '..'in path.parts or name in names:return False
        names.add(name);target=(root/path).resolve()
        if not target.is_relative_to(root)or hashlib.sha256(target.read_bytes()).hexdigest()!=record['sha256']:return False
    return any(r['path']=='state.json'and r['sha256']==prior['state_sha256']for r in records)


def parameter_complete(state):
    from prefix_cover import body_leaf_accounting
    try:
        cover=state['seed_coverage']
        count=cover['finite_seed_count']
        if (cover.get('complete') is not True or cover.get('unresolved') or
            type(count) is not int or count<0 or
            len(state['seeds'])!=count or len(state['branches'])!=count):
            return False
        if count==0 and cover.get('excluded',0)<1:
            return False
        for bi,branch in enumerate(state['branches']):
            if branch.get('complete') is not True:
                return False
            if branch.get('seed_excluded'):
                if not branch.get('exclusion_reason') or branch.get('rows'):
                    return False
                if branch.get('exclusion_kind')=='interval_full_cover' or 'interval_full_cover'in branch:
                    from precompile_cover import SCHEMA as interval_schema
                    ref=branch.get('interval_full_cover',{})
                    if ref.get('schema')!=interval_schema or ref.get('complete_exclusion')is not True:return False
                if branch.get('empty_seed_isometry'):
                    from seed_empty_reuse import validate
                    if not validate(state,bi):return False
                continue
            if branch['elimination']['status']!='finite-cover':
                return False
            degree=branch['elimination']['degree']
            if (branch['elimination'].get('infinity_required') is not True or
                branch['root_cover']['degree']!=degree or
                branch['root_cover']['complex_root_count']!=degree):
                return False
            roots=branch['root_cover']['parameters'];rows=branch['rows']
            if not roots or not roots[-1].get('infinity') or len(rows)!=len(roots):
                return False
            for i,(root,row) in enumerate(zip(roots,rows)):
                if row['parameter']!=root or row.get('complete') is not True:
                    return False
                if row['interval'].get('excluded') is True:
                    if row.get('excluded') is not True:
                        return False
                    continue
                values=row['exact_values'];results=row['exact_results']
                if root.get('infinity'):
                    expected=[None]
                else:
                    factors=branch['factor_cover']
                    if not factors:
                        return False
                    if sum(f['degree']*f['multiplicity'] for f in factors)!=branch['elimination']['degree']:
                        return False
                    expected=[]
                    for factor in factors:
                        relevant=any(i in r['rows'] for r in factor['potential_real'])
                        if relevant and not factor.get('requires_exact'):
                            return False
                        if factor.get('requires_exact'):
                            if factor.get('exact_complete') is not True:
                                return False
                            coverage=factor['exact_coverage']
                            if coverage['complex_roots']!=coverage['degree'] or coverage['degree']!=factor['degree']:
                                return False
                            if coverage['real_roots']!=len(factor['exact_roots']):
                                return False
                            for record in factor['exact_roots']:
                                if i in record['rows'] and record['value'] not in expected:
                                    expected.append(record['value'])
                if values!=expected or len(results)!=len(values):
                    return False
                for result in results:
                    if (result.get('complete') is not True or result.get('checkpoint') or
                        result.get('terminal_open') or result.get('status') not in ('excluded','admissible') or
                        not body_leaf_accounting(result) or
                        any(r.get('status')=='open' for r in result.get('rows',[]))):
                        return False
        return True
    except (KeyError,TypeError,ValueError):
        return False


def committed_complete(state,out,expected_binding):
    try:
        if (state.get('status')!='complete' or state['binding']!=expected_binding or
            state['stack'] or state['open']):
            return False
        public=state['public']
        if not isinstance(public,dict):
            return False
        if (public.get('count_is_complete') is not True or
            public['count']!=len(public['realizations']) or
            public['labeled_metric_count']!=len(state['bank'])):
            return False
        if state['route']=='finite':
            import prismatic
            return state['plan'].get('complete') is True and state['nodes']>0 and prismatic.accounted(state)
        if state['route']=='two_rung_patch':
            import two_rung_patch
            return (not state['bank'] and public['count']==0 and
                    two_rung_patch.complete(state, out, expected_binding))
        if state['route']=='independent_pieces':
            import rigid_piece_engine
            piece_out=Path(out)/'pieces';raw=(piece_out/'state.json').read_bytes()
            if hashlib.sha256(raw).hexdigest()!=state.get('independent_pieces_state_sha256'):return False
            pieces=json.loads(raw)
            identity=dict(binding=expected_binding,faces_sha256=rigid_piece_engine.digest(state['faces']),
                          selection_sha256=rigid_piece_engine.digest(state['independent_piece_selection']))
            if not rigid_piece_engine.complete(pieces,piece_out,identity):return False
            # Geometry bounds may have integer vertex keys in memory and
            # string keys after JSON checkpointing. Compare their persistent
            # representation, retaining every body field and exact metric.
            def metrics(bank):return {tuple(b['squared_distances_exact']):json.loads(json.dumps(b)) for b in bank}
            return metrics(pieces['bank'])==metrics(state['bank']) and len(metrics(state['bank']))==len(state['bank'])
        if state['route']=='finite_ports':
            import finite_ports
            port_out=Path(out)/'ports';raw=(port_out/'state.json').read_bytes()
            if hashlib.sha256(raw).hexdigest()!=state.get('finite_ports_state_sha256'):return False
            ports=finite_ports.read_state(port_out/'state.json')
            if not finite_ports.complete(ports,port_out,finite_ports.identity(state['faces'],expected_binding)):return False
            def bodies(bank):
                return {tuple(b['squared_distances_exact']):{k:v for k,v in b.items() if k!='id'} for b in bank}
            expected=bodies(ports['bank']);actual=bodies(state['bank'])
            return expected==actual and len(actual)==len(state['bank'])
        if state['route']=='native_prefix':
            import native_prefix
            if not prior_parameter_bound(state,out):return False
            native_out=Path(out)/'native';raw=(native_out/'state.json').read_bytes()
            if hashlib.sha256(raw).hexdigest()!=state.get('native_state_sha256'):return False
            native=json.loads(raw)
            if not native_prefix.complete(native,native_out,native_prefix.identity(state['faces'],expected_binding)):return False
            def bodies(bank):
                return {tuple(b['squared_distances_exact']):{k:v for k,v in b.items()if k!='id'}for b in bank}
            expected=bodies(native['bank']);actual=bodies(state['bank'])
            prior={tuple(b['squared_distances_exact'])for b in state.get('prior_parameter',{}).get('bank',[])}
            return expected==actual and len(actual)==len(state['bank'])and prior<=set(actual)
        if state['route']!='one_parameter':
            return False
        raw=(Path(out)/'parameter/state.json').read_bytes()
        if hashlib.sha256(raw).hexdigest()!=state['parameter_state_sha256']:
            return False
        parameter=json.loads(raw)
        faces_hash=hashlib.sha256(json.dumps(state['faces'],separators=(',',':')).encode()).hexdigest()
        if parameter.get('faces_sha256')!=faces_hash:
            return False
        if state.get('parameter',{}).get('coverage_kind')=='recursive_islands':
            import island_contracts
            island_out=Path(out)/'parameter/islands'
            island_raw=(island_out/'state.json').read_bytes()
            if hashlib.sha256(island_raw).hexdigest()!=state['parameter'].get('island_state_sha256'):
                return False
            islands=json.loads(island_raw)
            identity=island_contracts.binding(state['faces'],Path(out)/'parameter/state.json',expected_binding)
            if not island_contracts.complete(islands,island_out,identity):
                return False
            def bodies(bank):
                return {tuple(body['squared_distances_exact']):{k:v for k,v in body.items() if k!='id'} for body in bank}
            expected=bodies(islands['bank']);actual=bodies(state['bank'])
            return expected==actual and len(actual)==len(state['bank'])
        if state.get('parameter',{}).get('coverage_kind') not in (None,'one_parameter'):
            return False
        from factor_root_cover import verify_artifact
        for branch in parameter['branches']:
            if not isinstance(branch,dict):
                return False
            cover=branch.get('root_cover',{})
            if any(key in cover for key in ('factor_isolation_sha256','factor_isolation_artifact','factor_records')):
                verify_artifact(Path(out)/'parameter',cover)
        import precompile_cover
        precompile_cover.verify_all(state['faces'],parameter,Path(out)/'parameter',expected_binding)
        if not parameter_complete(parameter):
            return False
        expected=set()
        for branch in parameter['branches']:
            for row in branch['rows']:
                for result in row.get('exact_results',[]):
                    expected.update(tuple(body['squared_distances_exact']) for body in result.get('bodies',[]))
        actual={tuple(body['squared_distances_exact']) for body in state['bank']}
        return expected==actual and len(actual)==len(state['bank'])
    except (OSError,KeyError,TypeError,ValueError):
        return False
