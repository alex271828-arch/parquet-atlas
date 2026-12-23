"""Finite real prefix cover in the selected normal engine package.

A pure-leading triangular subset supplies every real coordinate branch. Original
constraints and exact reconstruction decide prefixes; unfinished suffixes remain
open. No SAT completion convention, prior producer adoption, or basis replay.
"""
from copy import deepcopy
from hashlib import sha256
import fcntl
import importlib
import json
import os
from pathlib import Path
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
SCHEMA='normal-triangular-real-prefix-v1'


def filehash(path):return sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_bytes())

def selected(binding):
    if not isinstance(binding,dict)or not {'input_sha256','source','runtime'}<=set(binding):
        raise ValueError('Complete normal-engine binding required')
    actual={p.name:filehash(p)for p in HERE.iterdir()if p.is_file()and p.suffix in('.py','.c','.h')and not p.name.startswith('test_')}
    if actual!=binding['source']:raise ValueError('Changed normal-engine source inventory')
    for filename in actual:
        if not filename.endswith('.py'):continue
        module=sys.modules.get(filename[:-3])
        if module is not None and (not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=HERE/filename):
            raise ImportError('A foreign normal-engine helper is loaded: '+filename)
    sys.path[:]=[str(HERE)]+[p for p in sys.path if p!=str(HERE)]
    import local_exact as E
    if E.runtime.identity()!=binding['runtime']:raise ValueError('Changed normal arithmetic runtime')
    N=importlib.import_module(E.z.__name__+'.z3num')
    U=importlib.import_module(E.z.__name__+'.z3util')
    E.z3_identity(E.z) # Optional modules must belong to the bound Python inventory.
    return E,N,U


def identity(document,binding):
    E,_,_=selected(binding)
    if document.get('normal_engine_binding')!=binding:
        raise ValueError('Input belongs to another normal-engine invocation')
    return dict(schema=SCHEMA,caller=deepcopy(binding),base=E.identity(document),
                source={str(Path(__file__).resolve()):filehash(__file__)})

class Unresolved(Exception):pass


class Triangular:
    def __init__(self,document,E,N,U):
        self.E,self.N,self.U=E,N,U;self.z=E.z;self.document=document
        self.program=E.Program(document) # Includes selected-embedding validation.
        self.names=document['variables'];embedding=document.get('embedding')
        theta_index=self.names.index(embedding['variable'])if embedding else None
        self.theta=E.constant(embedding['selected_expression'])if embedding else None
        self.coordinates=[i for i in range(len(self.names))if i!=theta_index]
        self.order=([theta_index]if embedding else[])+list(reversed(self.coordinates))
        self.initial=[self.theta.sexpr()]if embedding else[]
        indexed=[self.z.RealVar(i)for i in range(len(self.order))]
        columns=[indexed[self.order.index(i)]for i in range(len(self.names))]
        # The native algebraic API accepts polynomial operators, not unevaluated
        # rational divisions introduced by the generic sparse-row translator.
        self.polynomials=[self.z.simplify(E.polynomial(row,columns))for row in document['equations']]
        # Activate a constraint only after all its syntactic variables are fixed.
        # Native polynomial sign evaluation avoids constructing algebraic
        # coefficients by substituting into expressions with unknown variables.
        positions={v.get_id():i for i,v in enumerate(self.program.variables)}
        relations={self.z.Z3_OP_EQ:'eq',self.z.Z3_OP_GT:'gt',self.z.Z3_OP_LT:'lt',
                   self.z.Z3_OP_GE:'ge',self.z.Z3_OP_LE:'le'}
        self.tests=[]
        for test in self.program.constraints+self.program.validation:
            variables=U.get_vars(test)
            if any(v.get_id()not in positions for v in variables):raise Unresolved('Unknown constraint variable')
            support={positions[v.get_id()]for v in variables};relation=relations.get(test.decl().kind())
            polynomial=None
            if relation and test.num_args()==2 and all(self.z.is_arith(c)for c in test.children()):
                difference=self.z.simplify(test.arg(0)-test.arg(1))
                polynomial=self.z.simplify(self.z.substitute(difference,*zip(self.program.variables,columns)))
            self.tests.append((test,support,relation,polynomial))
        candidates={i:[]for i in self.coordinates}
        for number,row in enumerate(document['equations']):
            coefficients={}
            for monomial,value in row:
                key=tuple(monomial[i]for i in self.coordinates)
                coefficient=self.z.RealVal(str(E.rational(value)))
                if theta_index is not None and monomial[theta_index]:coefficient*=self.theta**monomial[theta_index]
                coefficients[key]=coefficients.get(key,self.z.RealVal(0))+coefficient
            nonzero=[]
            for key,value in coefficients.items():
                value=self.z.simplify(value)
                if not(self.z.is_rational_value(value)or self.z.is_algebraic_value(value)):
                    raise Unresolved('Unrecognized exact constant-field coefficient')
                if not self.z.is_true(self.z.simplify(value==0)):nonzero.append((key,value))
            if not nonzero:continue
            lead,coefficient=max(nonzero,key=lambda item:item[0])
            support=[j for j,e in enumerate(lead)if e]
            if len(support)==1:
                j=support[0];i=self.coordinates[j]
                candidates[i].append((lead[j],len(row),number,coefficient.sexpr()))
        self.recipe=[]
        for i in self.order[len(self.initial):]:
            choices=sorted(candidates[i])
            if choices:
                degree,_,number,coefficient=choices[0]
                self.recipe.append(dict(variable=self.names[i],row=number,degree=degree,leading_coefficient=coefficient))
            else:self.recipe.append(None)

    def values(self,strings):return [self.E.exact.exact_z3_scalar(s)for s in strings]
    def original_order(self,strings):
        answer=[None]*len(self.order)
        for i,value in zip(self.order,strings):answer[i]=value
        if any(v is None for v in answer):raise Unresolved('Incomplete full tuple')
        return answer
    def filter(self,strings,deadline=float('inf'),*,on_constraint=None):
        self.active_operation=None
        values=self.values(strings);assigned=set(self.order[:len(values)])
        replacements=[(self.program.variables[i],value)for i,value in zip(self.order,values)]
        numerals=[self.N.Numeral(v)for v in values]
        for index,(test,support,relation,polynomial)in enumerate(self.tests):
            if monotonic()>=deadline:raise TimeoutError('Exact assigned-constraint allowance')
            if not support<=assigned:continue
            self.active_operation=dict(index=index,support=sorted(support),
                method=('rational_constant_sign'if self.z.is_rational_value(polynomial)else'native_polynomial_sign')if polynomial is not None else'exact_boolean')
            if on_constraint is not None:on_constraint(self.active_operation)
            if polynomial is not None:
                if self.z.is_rational_value(polynomial):
                    # Native eval_sign_at rejects constants at ANY vector size.
                    rational=polynomial.as_fraction();sign=int(rational>0)-int(rational<0)
                elif not numerals:raise Unresolved('Unsupported empty-suffix predicate')
                else:sign=self.N.eval_sign_at(polynomial,numerals)
                if sign not in(-1,0,1):raise Unresolved('Unexpected exact polynomial sign')
                passes={'eq':sign==0,'gt':sign>0,'lt':sign<0,'ge':sign>=0,'le':sign<=0}[relation]
                self.active_operation=None
                if not passes:return index
                continue
            result=self.z.simplify(self.z.substitute(test,*replacements))
            if self.z.is_false(result):self.active_operation=None;return index
            if not self.z.is_true(result):
                raise Unresolved('A fully assigned exact constraint was undecided')
            self.active_operation=None
        return None
    def roots(self,strings):
        step=self.recipe[len(strings)-len(self.initial)]
        if step is None:raise Unresolved('No pure-leading polynomial for the next coordinate')
        values=[self.N.Numeral(v)for v in self.values(strings)]
        return [root.sexpr()for root in self.N.isolate_roots(self.polynomials[step['row']],values)]
    def equal(self,left,right):
        if len(left)!=len(right):return False
        for a,b in zip(self.values(left),self.values(right)):
            answer=self.z.simplify(a==b)
            if self.z.is_false(answer):return False
            if not self.z.is_true(answer):raise Unresolved('Exact coordinate equality was undecided')
        return True


def _check_state(state,binding,document,E):
    if state.get('schema')!=SCHEMA or state.get('binding')!=binding:raise ValueError('Changed lex input/source/runtime/prior bank')
    if state.get('geometry_complete')is not False or state.get('realization_counts')is not None:raise ValueError('Local cover cannot claim body counts')
    nodes=state['nodes'];frontier=state['frontier']
    if len(frontier)!=len(set(frontier))or any(i not in nodes for i in frontier):raise ValueError('Malformed suffix frontier')
    if set(nodes)!=set(str(i)for i in range(state['next_node']))or nodes['0']['values']!=state['initial']:
        raise ValueError('Missing root or node identity')
    parents={i:0 for i in nodes};parents['0']=1;accepted=set()
    terminal={'expanded','excluded','accepted','duplicate'}
    for key,node in nodes.items():
        phase=node['phase'];values=node['values']
        if phase not in terminal|{'queued','isolating','roots','tuple'}:raise ValueError('Unknown suffix phase')
        if not len(state['initial'])<=len(values)<=len(document['variables']):raise ValueError('Malformed suffix length')
        if phase in('isolating','roots','expanded')and len(values)==len(document['variables']):raise ValueError('Root operation on a full tuple')
        if phase=='tuple'and len(values)!=len(document['variables']):raise ValueError('Premature full-tuple phase')
        if (key in frontier)!=(phase not in terminal):raise ValueError('Frontier/decision mismatch')
        if phase=='expanded':
            roots=node['roots'];children=node['children']
            if len(roots)!=len(children)or len(children)!=len(set(children)):raise ValueError('Missing isolated-root branch')
            for root,child in zip(roots,children):
                if child not in nodes or nodes[child]['values']!=values+[root]:raise ValueError('Changed root/child association')
                parents[child]+=1
        if phase in('accepted','duplicate'):
            if len(values)!=len(document['variables']):raise ValueError('Accepted incomplete tuple')
            accepted.add(node['prefix_id'])
    if any(v!=1 for v in parents.values()):raise ValueError('Orphan or multiply owned suffix')
    for index,record in enumerate(state['prefixes']):
        if (record.get('id')!=index+1 or record.get('status')!='exact_local_prefix'
            or record.get('record_sha256')!=E.digest({k:v for k,v in record.items()if k!='record_sha256'})
            or len(record['variable_values'])!=len(document['variables'])
            or len(record['coordinate_values'])!=3*len(document['points'])
            or [v for v,_ in record['points']]!=sorted(v for v,_ in document['points'])):
            raise ValueError('Malformed exact prefix')
    if accepted!=set(range(1,len(state['prefixes'])+1)):raise ValueError('Unaccounted accepted prefix')
    if state['complete_local_prefix_cover']!=bool(not frontier):raise ValueError('Incomplete suffix cover')
    if state.get('stop_kind')not in(None,'complete','chunk','deadline','unresolved'):raise ValueError('Unknown stop kind')
    if state['complete_local_prefix_cover']and state.get('stop_kind')!='complete':raise ValueError('Missing completion stop kind')
    return True


def check_state(state,expected,document):
    """Cheap source/runtime/data accounting; no triangular construction or roots."""
    if identity(document,expected['caller'])!=expected:raise ValueError('Changed expected exact prefix binding')
    E,_,_=selected(expected['caller'])
    return _check_state(state,expected,document,E)


def run(document,out,deadline,*,binding,max_nodes=1024,on_commit=None):
    """Advance one bounded chunk under the caller's unchanged absolute deadline."""
    if type(max_nodes)is not int or max_nodes<1:raise ValueError('Positive node chunk required')
    expected=identity(document,binding);E,N,U=selected(binding)
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    with(out/'.lock').open('a')as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as error:raise RuntimeError('Lex output already owned')from error
        path=out/'state.json'
        if path.exists():
            state=read(path);_check_state(state,expected,document,E)
            if read(out/'input.json')!=document:raise ValueError('Changed retained exact prefix input')
            if state['complete_local_prefix_cover']:return state
        else:state=None
        start=monotonic()
        T=Triangular(document,E,N,U)
        if state is None:
            E.save(out/'input.json',document)
            state=dict(schema=SCHEMA,binding=expected,initial=T.initial,recipe=T.recipe,
                nodes={'0':dict(values=T.initial,phase='queued')},frontier=['0'],next_node=1,prefixes=[],
                complete_local_prefix_cover=False,geometry_complete=False,realization_counts=None,seconds=0,stop_kind=None)
            E.save(path,state)
        elif state['initial']!=T.initial or state['recipe']!=T.recipe:raise ValueError('Changed triangular recipe')
        def commit(stage):
            if state['complete_local_prefix_cover']:state['stop_kind']='complete'
            state['stage']=stage;E.save(path,state)
            if on_commit is not None:on_commit(stage,state)
        work=0
        state.pop('reason',None)
        state['active_operation']=None;state['stop_kind']=None
        try:
            while state['frontier']and monotonic()<deadline and work<max_nodes:
                key=state['frontier'][-1];node=state['nodes'][key]
                if node['phase']=='roots':
                    children=[]
                    for value in node['roots']:
                        child=str(state['next_node']);state['next_node']+=1;children.append(child)
                        state['nodes'][child]=dict(values=node['values']+[value],phase='queued')
                    node.update(phase='expanded',children=children)
                    state['frontier'].pop();state['frontier'].extend(reversed(children));work+=1
                    if not state['frontier']:state['complete_local_prefix_cover']=True
                    commit('children_committed');continue
                if node['phase']=='queued':
                    contradiction=T.filter(node['values'],deadline)
                    if contradiction is not None:
                        node.update(phase='excluded',constraint_index=contradiction);state['frontier'].pop();work+=1
                        if not state['frontier']:state['complete_local_prefix_cover']=True
                        commit('suffix_excluded');continue
                    node['phase']='tuple'if len(node['values'])==len(T.order)else'isolating'
                    commit(node['phase'])
                if node['phase']=='isolating':
                    roots=T.roots(node['values']);node.update(phase='roots',roots=roots)
                    commit('roots_committed');continue
                if node['phase']=='tuple':
                    values=T.original_order(node['values']);source=None
                    for record in state['prefixes']:
                        if T.equal(values,record['variable_values']):source=record;break
                    if source is None:record=T.program.reconstruct(dict(variable_values=values),deadline)
                    else:
                        record=deepcopy(source);record.pop('id',None);record.pop('record_sha256',None)
                        node['reused_tuple']=dict(kind='committed_prefix',record_sha256=source['record_sha256'],source_id=source['id'])
                    duplicate=next((r for r in state['prefixes']if T.equal(record['coordinate_values'],r['coordinate_values'])),None)
                    if duplicate is None:
                        record['id']=len(state['prefixes'])+1;record['record_sha256']=E.digest(record)
                        state['prefixes'].append(record);node.update(phase='accepted',prefix_id=record['id'])
                    else:node.update(phase='duplicate',prefix_id=duplicate['id'])
                    state['frontier'].pop();work+=1
                    if not state['frontier']:state['complete_local_prefix_cover']=True
                    commit('prefix_committed')
            if state['frontier']:
                state['stop_kind']='deadline'if monotonic()>=deadline else'chunk'
                state['reason']='Work allowance or node chunk; retained suffix frontier'
            else:state['stop_kind']='complete'
        except (Unresolved,TimeoutError,ArithmeticError,E.z.Z3Exception)as error:
            state['reason']=str(error);state['stop_kind']='unresolved'
            operation=getattr(T,'active_operation',None)
            if operation is not None:state['active_operation']=dict(node=state['frontier'][-1],**operation)
        state['seconds']+=monotonic()-start
        _check_state(state,expected,document,E)
        commit('complete'if state['complete_local_prefix_cover']else'open')
        return state
