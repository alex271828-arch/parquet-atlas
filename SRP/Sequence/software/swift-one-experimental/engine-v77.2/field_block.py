"""Small implicit metric block over a source-selected polynomial ring.

Prototype arithmetic backend only; caller supplies a checked local plan and a
complete ordered variable list. No case planner, field rediscovery or solver.
"""
from copy import deepcopy
from itertools import combinations
from sympy import Symbol
from sympy.polys.rings import ring
from polygon_field import Unsupported


class FieldBlock:
    @classmethod
    def from_native(cls,field,base_size,base_labels,variable_names,system,rows,events):
        """Pad the saved prefix into a larger ring without replaying operations."""
        old_names=list(map(str,system['variables']))
        if (list(variable_names[:len(old_names)])!=old_names
            or len(rows)!=len(system['equations'])or system.get('guards')!=[]
            or system['field']is not field.K):
            raise ValueError('Changed native prefix/ring association')
        obj=cls(field,base_size,base_labels,variable_names)
        extra=len(variable_names)-len(old_names)
        def lift(p):
            if p.ring!=system['ring']:raise ValueError('Changed prefix polynomial ring')
            return obj.R.from_dict({m+(0,)*extra:c for m,c in p.items()})
        obj.used_names=list(old_names);obj.variables=[obj.symbols[n]for n in old_names]
        obj.points={v:tuple(lift(p)for p in point)for v,point in system['points'].items()}
        if not obj.fixed<=obj.points.keys():raise ValueError('Missing fixed prefix labels')
        obj.equations=[dict(expression=lift(p),kind=row['kind'],provenance=deepcopy(row['provenance']))
            for p,row in zip(system['equations'],rows)]
        obj.events=deepcopy(events)
        return obj

    def __init__(self,field,base_size,base_labels,variable_names):
        if (not variable_names or len(set(variable_names))!=len(variable_names)
            or any(not isinstance(n,str)or not n.isidentifier()for n in variable_names)):
            raise ValueError('Distinct predeclared coordinate variables required')
        self.field=field;self.K=field.K
        self.R=ring(tuple(Symbol(n,real=True)for n in variable_names),self.K)[0]
        self.generators=dict(zip(variable_names,self.R.gens));self.variable_names=list(variable_names)
        self.symbols=dict(zip(variable_names,self.R.symbols));self.used_names=[]
        seed,self.weights,self.scale=field.weighted_seed(base_size,base_labels)
        self.points={v:tuple(self.R(x)for x in p)for v,p in seed.items()};self.fixed=set(seed)
        self.variables=[];self.events=[];self.equations=[]

    def scalar(self,value):
        # The caller supplies native coefficients made by this field context.
        # Do not ask domain membership to discover a new algebraic embedding.
        if not self.K.of_type(value):raise Unsupported('Native input-field scalar required')
        if not self.K.is_QQ and (value.mod!=self.K.mod.to_list()or value.dom!=self.K.dom):
            raise Unsupported('Native scalar has a different modulus or rational domain')
        return value

    def coordinates(self,vertex,axes):
        if vertex in self.points:raise ValueError('Coordinate target must be new')
        result={}
        for i in axes:
            name='v'+str(len(self.events))+'_'+str(i)
            if name not in self.generators or name in self.used_names:
                raise Unsupported('Predeclared variable list does not match construction')
            result[i]=self.generators[name];self.used_names.append(name);self.variables.append(self.symbols[name])
        return result

    def equation(self,value,kind,provenance):
        value=self.R(value)
        if any(sum(m)>2 for m in value):raise Unsupported('Nonquadratic implicit metric row')
        self.equations.append(dict(expression=value,kind=kind,provenance=deepcopy(provenance)))

    def squared(self,a,b):
        return sum(((x-y)**2*w for w,x,y in zip(self.weights,a,b)),self.R.zero)

    def ground(self,p):
        if any(any(m)for m in p):raise Unsupported('Fixed circle pivot is not constant')
        return p.get((0,)*self.R.ngens,self.K.zero)

    def circle(self,vertex,anchors,radii,*,pivot_order=(0,1,2)):
        if len(anchors)!=2 or len(set(anchors))!=2 or not set(anchors)<=self.points.keys():
            raise ValueError('Two distinct known anchors required')
        if sorted(pivot_order)!=[0,1,2]or len(radii)!=2:raise ValueError('Malformed circle data')
        A,B=(self.points[a]for a in anchors);ra,rb=map(self.scalar,radii)
        normal=tuple((b-a)*(2*w)for w,a,b in zip(self.weights,A,B))
        rhs=sum(((b*b-a*a)*w for w,a,b in zip(self.weights,A,B)),self.R.zero)+(ra-rb)
        fixed=set(anchors)<=self.fixed
        pivot=next((i for i in pivot_order if self.ground(normal[i])),None)if fixed else None
        if pivot is None:
            variables=self.coordinates(vertex,(0,1,2));point=tuple(variables[i]for i in range(3))
            for anchor,radius in zip(anchors,(ra,rb)):
                self.equation(self.squared(point,self.points[anchor])-radius,'circle_distance',dict(vertex=vertex,anchor=anchor))
        else:
            variables=self.coordinates(vertex,tuple(i for i in range(3)if i!=pivot))
            point=[variables.get(i)for i in range(3)]
            point[pivot]=(rhs-sum((normal[i]*variables[i]for i in variables),self.R.zero))*(self.K.one/self.ground(normal[pivot]))
            point=tuple(point)
            self.equation(self.squared(point,A)-ra,'circle_quadric',dict(vertex=vertex,anchors=list(anchors)))
        self.points[vertex]=point
        self.events.append(dict(kind='circle',vertex=vertex,anchors=list(anchors),fixed_seed_anchors=fixed,pivot=pivot))
        return point

    def sphere(self,vertex,anchors,radii):
        if len(anchors)!=3 or len(set(anchors))!=3 or not set(anchors)<=self.points.keys()or len(radii)!=3:
            raise ValueError('Three distinct known sphere anchors and radii required')
        coordinates=self.coordinates(vertex,(0,1,2));point=tuple(coordinates[i]for i in range(3))
        for anchor,radius in zip(anchors,map(self.scalar,radii)):
            self.equation(self.squared(point,self.points[anchor])-radius,'sphere_distance',dict(vertex=vertex,anchor=anchor))
        self.points[vertex]=point;self.events.append(dict(kind='sphere',vertex=vertex,anchors=list(anchors)))
        return point

    def panel(self,face,anchors,index=None):
        if len(anchors)!=3 or len(set(anchors))!=3 or not set(anchors)<=set(face)&self.points.keys():
            raise ValueError('Three known panel corners required')
        coefficients=self.field.affine_weights(len(face),tuple(face.index(v)for v in anchors))
        known=[self.points[a]for a in anchors]
        for v,coeff in zip(face,coefficients):
            point=tuple(sum((p[i]*c for c,p in zip(coeff,known)),self.R.zero)for i in range(3))
            if v in self.points:
                for axis,(x,y)in enumerate(zip(point,self.points[v])):
                    self.equation(x-y,'known_panel_coordinate',dict(face=index,vertex=v,axis=axis))
            else:self.points[v]=point
        self.events.append(dict(kind='panel',face=index,anchors=list(anchors)))

    def chord(self,a,b,value,provenance=None):
        self.equation(self.squared(self.points[a],self.points[b])-self.scalar(value),'original_chord',
            dict(pair=[a,b],source=provenance))

    def original_chords(self,faces,*,previous_known=()):
        """Append literal occurrences newly available after an old known set."""
        previous_known=set(previous_known);added=[]
        records={}
        for fi,face in enumerate(faces):
            if len(face)<3 or len(set(face))!=len(face):raise ValueError('Invalid regular face')
            for i,j in combinations(range(len(face)),2):
                pair=tuple(sorted((face[i],face[j])))
                records.setdefault(pair,[]).append((self.field.chord(len(face),j-i),fi,[i,j]))
        for (a,b),rows in records.items():
            if a in self.points and b in self.points and not {a,b}<=previous_known:
                for value,fi,positions in rows:
                    self.chord(a,b,value,dict(face=fi,positions=positions))
                    added.append(dict(face=fi,positions=list(positions),pair=[a,b]))
        return added

    def system(self):
        if self.used_names!=self.variable_names:raise Unsupported('Unused or misordered predeclared variables')
        return dict(field=self.K,ring=self.R,equations=[r['expression']for r in self.equations],
            variables=list(self.R.symbols),original_variables=list(self.R.symbols),points=self.points,
            guards=[],eliminated=[],free=list(self.R.symbols))

    coefficient_system=system
