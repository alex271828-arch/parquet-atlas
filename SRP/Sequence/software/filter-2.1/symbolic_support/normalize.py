"""Normalize isosceles sphere lifts on the closed negative-cosine chart."""
from .proper_lifts import _DAG

def require(condition, message):
    if not condition:
        raise ValueError(message)


class NormalizedDAG(_DAG):
    def add(self, a, b): return self.node('+', a, b)
    def div(self, a, b): return self.node('/', a, b)


def rewrite(model, accepted):
    """Rebuild once, applying all independently checked seed-only replacements."""
    coords = dict(zip(model['labels'], model['positions']))
    by_node = {h['node']: (h, proof) for h, proof in accepted}
    dag = NormalizedDAG(); mapping = {}; overrides = {}; replacements = {}
    def scale(q, a): return [dag.mul(q, x) for x in a]
    def plus(a, b): return [dag.add(x, y) for x, y in zip(a, b)]
    cos_index = next(i for i,n in enumerate(model['nodes']) if tuple(n)==('seedcos',0))
    sin_index = next(i for i,n in enumerate(model['nodes']) if tuple(n)==('seedsin',0))
    for i, (op, *args) in enumerate(model['nodes']):
        if i in overrides:
            mapping[i] = overrides[i]
        elif i in by_node:
            height, proof = by_node[i]
            anchor, hinge, left, right = (proof[k] for k in ['anchor', 'hinge', 'left', 'right'])
            pos = {v: [mapping[j] for j in coords[v]] for v in [anchor, hinge, left, right]}
            u = dag.minus(pos[hinge], pos[anchor]); e = dag.minus(pos[left], pos[anchor]); f = dag.minus(pos[right], pos[anchor])
            a = dag.dot(e, u); r = dag.minus(e, scale(a, u)); w = dag.cross(u, r); b2 = dag.dot(r, r)
            si = mapping[sin_index]
            if proof['sine_sign'] == -1: si = dag.sub(dag.zero, si)
            tau = dag.div(si, dag.sub(dag.one, mapping[cos_index]))
            normal = dag.minus(dag.minus(scale(b2, u), scale(a, r)), scale(dag.mul(a, tau), w))
            n2 = dag.dot(normal, normal)
            foot = scale(dag.div(dag.one, dag.mul(dag.node('int', 2), dag.add(dag.one, dag.dot(e, f)))), plus(e, f))
            zrad = dag.div(dag.sub(dag.one, dag.dot(foot, foot)), n2)
            name = height['name'] + '_normalized'
            znode = dag.node('var', name)
            old = [[mapping[j] for j in coords[v]] for v in height['centers']]
            oldnormal = dag.cross(dag.minus(old[1], old[0]), dag.minus(old[2], old[0]))
            mapping[i] = dag.mul(znode, dag.dot(normal, oldnormal))
            position = plus(pos[anchor], plus(foot, scale(znode, normal)))
            for oldnode, newnode in zip(coords[height['vertex']], position):
                require(oldnode not in overrides or overrides[oldnode] == newnode, 'Conflicting coordinate rewrites')
                overrides[oldnode] = newnode
            replacements[i] = dict(node=znode, radicand=zrad, name=name)
        elif op in ('+', '-', '*', '/'):
            mapping[i] = dag.node(op, *(mapping[j] for j in args))
        else:
            mapping[i] = dag.node(op, *args)
    result = dict(model, nodes=dag.nodes, closures=[dict(row) for row in model['closures']])
    result['positions'] = [[mapping[j] for j in row] for row in model['positions']]
    result['assertions'] = [[op, mapping[a], mapping[b]] for op, a, b in model['assertions']]
    result['heights'] = [dict(row, **replacements[row['node']]) if row['node'] in replacements
        else dict(row, node=mapping[row['node']], radicand=mapping[row['radicand']]) for row in model['heights']]
    for row in result['closures']:
        for key in ('lhs', 'rhs', 'constant', 'coefficient', 'signed', 'norm', 'node', 'radicand'):
            if key in row: row[key] = mapping[row[key]]
    result['normalized_seed_lifts'] = [proof for _, proof in accepted]
    result['normalized_domain_charts'] = [1]
    return result



def adjacent_ray(face, anchor, hinge):
    i = face.index(anchor)
    a,b = face[i-1],face[(i+1)%len(face)]
    if hinge == a:
        return b
    if hinge == b:
        return a
    raise ValueError("The hinge must be an actual face edge")


def eligible(model, faces, plan):
    folds = [row for row in plan['witness']['steps'] if row['op']=='fold']
    if len(folds)!=1:
        return []
    fold = folds[0]
    parent,child = (faces[fold[k]] for k in ('from_face','to_face'))
    if len(parent) != len(child):
        return []
    coords = dict(zip(model['labels'], model['positions']))
    edges = {tuple(sorted((v,f[i-1]))) for f in faces for i,v in enumerate(f)}
    accepted = []
    for height in model['heights']:
        v=height['vertex']
        if len(set(coords[v]))!=3 or min(coords[v])<=height['node']:
            continue
        centers = set(height['centers'])
        if not all(tuple(sorted((c,v))) in edges for c in centers):
            continue
        for anchor,hinge in (fold['edge'],fold['edge'][::-1]):
            left = adjacent_ray(parent,anchor,hinge)
            right = adjacent_ray(child,anchor,hinge)
            if centers!={anchor,left,right} or len(centers)!=3:
                continue
            if max(j for w in (anchor,hinge,left,right) for j in coords[w])>=height['node']:
                continue
            # Facing the oriented parent normal, its interior lies to the left
            # of its directed edge. At zero fold the child is on the opposite
            # side. Its normal rotates by minus the fold around the parent's
            # directed edge. Thus the child transverse ray in the (r,u x r)
            # basis has coefficients (-seedcos, sign*seedsin).
            sign = 1 if parent[(parent.index(anchor)+1)%len(parent)]==hinge else -1
            accepted.append((height,dict(anchor=anchor,hinge=hinge,left=left,right=right,
                                         sine_sign=sign,vertex=v)))
            break
    return accepted
