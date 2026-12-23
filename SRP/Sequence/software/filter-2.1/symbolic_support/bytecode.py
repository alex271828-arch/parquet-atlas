"""Compile necessary signed circuit conditions with rigorous binary64 constants."""
import math
from flint import arb, ctx

def bounds(x):
    # Compare the binary64 endpoints back to Arb. Conversion alone does not certify a bound.
    if not x.is_finite():
        raise ArithmeticError('Nonfinite Arb constant')
    lo,hi = float(x.lower()),float(x.upper())
    while math.isfinite(lo) and not arb(lo) <= x:
        lo = math.nextafter(lo,-math.inf)
    while math.isfinite(hi) and not arb(hi) >= x:
        hi = math.nextafter(hi,math.inf)
    if not math.isfinite(lo) or not math.isfinite(hi):
        raise ArithmeticError('Constant does not have finite binary64 bounds')
    return lo,hi

def compile_prefix(model, max_heights):
    """Select live gates of early closing distances; every selected assertion is necessary."""
    nodes=model['nodes']
    heights=model['heights'][:max_heights]
    depth={}
    by_node={h['node']:j+1 for j,h in enumerate(model['heights'])}
    for i,(op,*args) in enumerate(nodes):
        if op in ('+','-','*','/'):
            depth[i]=max(depth[x] for x in args)
        elif op=='var' and i in by_node:
            depth[i]=by_node[i]
        elif op in ('int','seedcos','seedsin') or op=='var' and args[0].startswith('corner_'):
            depth[i]=0
        else:
            raise ValueError('Unexpected gate in signed fold circuit')
    tests=set()
    selected=[]
    for r in model['closures']:
        if r['kind'] not in ('fourth_neighbor','joining_distance'):
            continue
        if max(depth[r['lhs']],depth[r['rhs']])<=len(heights):
            tests.add((1,r['lhs'],r['rhs']))
            selected.append(r['edge'])
        if 'signed' in r and depth[r['signed']]<=len(heights):
            tests.add((1,r['signed'],0))
        if 'norm' in r and depth[r['norm']]<=len(heights):
            # Independently necessary fourth-neighbor eliminant on all height signs.
            if nodes[0] != ['int',0] and nodes[0] != ('int',0):
                raise ValueError('Missing zero gate')
            tests.add((1,r['norm'],0))
    for typ,a,b in model['assertions']:
        if typ in ('>','=','>=') and max(depth[a],depth[b])<=len(heights):
            tests.add(({'>':0,'=':1,'>=':2}[typ],a,b))
    live=set()
    todo=[i for _,a,b in tests for i in (a,b)]
    for h in heights:
        if depth[h['radicand']]>=by_node[h['node']]:
            raise ValueError('Height depends on its own or a later sign')
        todo.extend([h['radicand'],h['node']])
    while todo:
        i=todo.pop()
        if i in live:continue
        live.add(i)
        op,*args=nodes[i]
        if op in ('+','-','*','/'):todo.extend(args)
    if not live:
        live.add(0)  # The vacuous prefix keeps the entire chart.
    key={i:j for j,i in enumerate(sorted(live))}
    lines=[f"{len(model['seed_edges'])} {len(live)} {len(heights)}"]
    ops={'+':3,'-':4,'*':5,'/':6}
    with ctx.workprec(192):
        for i in sorted(live):
            op,*args=nodes[i]
            a=b=0; lo=hi=0.
            if op=='int':
                code=0;lo,hi=bounds(arb(args[0]))
            elif op in ('seedcos','seedsin'):
                code=1 if op=='seedcos' else 2;a=args[0]
            elif op=='var' and i in by_node:
                code=7
            elif op=='var':
                code=0;size=int(args[0][7:]);lo,hi=bounds(1/(arb.pi()/size).tan())
            else:
                code=ops[op];a,b=[key[j] for j in args]
            lines.append(f'{code} {a} {b} {depth[i]} {lo:.17g} {hi:.17g}')
    lines.extend(f"{key[h['node']]} {key[h['radicand']]}" for h in heights)
    lines.append(str(len(tests)))
    lines.extend(f'{max(depth[a],depth[b])} {cmp} {key[a]} {key[b]}' for cmp,a,b in sorted(tests))
    return '\n'.join(lines)+'\n',dict(heights=len(heights),scalar_gates=len(live),
            necessary_tests=len(tests),closing_edges=selected)

