"""Render already reduced exact sparse data; never construct a field or solve.

The bound trusted exporter supplies irreducibility and selected real embedding.
This adapter checks the serialized coefficient/variable association only.
"""
import ast
from fractions import Fraction
import re

ENCODING='Single QQ coefficient, or descending ANP coefficients in the saved selected generator'


def rational(value):
    if not isinstance(value,str)or re.fullmatch(r'-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?',value)is None:
        raise ValueError('Canonical exact rational string required')
    result=Fraction(value)
    if str(result)!=value:raise ValueError('Noncanonical rational coefficient')
    return result


def identifiers(values):
    if (not isinstance(values,list)or not values or len(set(values))!=len(values)
        or any(not isinstance(v,str)or re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*',v)is None for v in values)):
        raise ValueError('Distinct identifier variables required')
    return values


def minpoly(text,variable,degree):
    """Restricted QQ[variable] parser, with no expression evaluation or field."""
    def add(a,b):
        out=dict(a)
        for k,v in b.items():out[k]=out.get(k,Fraction(0))+v
        return {k:v for k,v in out.items()if v}
    def mul(a,b):
        out={}
        for k,v in a.items():
            for j,w in b.items():out[k+j]=out.get(k+j,Fraction(0))+v*w
        if out and max(out)>degree:raise ValueError('Minimal polynomial exceeds declared degree')
        return {k:v for k,v in out.items()if v}
    def visit(n):
        if isinstance(n,ast.Constant)and type(n.value)is int:return {0:Fraction(n.value)}if n.value else {}
        if isinstance(n,ast.Name)and n.id==variable:return {1:Fraction(1)}
        if isinstance(n,ast.UnaryOp)and isinstance(n.op,(ast.UAdd,ast.USub)):
            a=visit(n.operand);return a if isinstance(n.op,ast.UAdd)else {k:-v for k,v in a.items()}
        if isinstance(n,ast.BinOp):
            if isinstance(n.op,ast.Pow):
                if not isinstance(n.right,ast.Constant)or type(n.right.value)is not int or not 0<=n.right.value<=degree:
                    raise ValueError('Literal nonnegative bounded polynomial power required')
                a=visit(n.left);out={0:Fraction(1)}
                for _ in range(n.right.value):out=mul(out,a)
                return out
            a,b=visit(n.left),visit(n.right)
            if isinstance(n.op,ast.Add):return add(a,b)
            if isinstance(n.op,ast.Sub):return add(a,{k:-v for k,v in b.items()})
            if isinstance(n.op,ast.Mult):return mul(a,b)
            if isinstance(n.op,ast.Div)and set(b)=={0}and b[0]:return {k:v/b[0]for k,v in a.items()}
        raise ValueError('Unsupported rational minimal-polynomial syntax')
    if not isinstance(text,str):raise ValueError('Minimal polynomial text required')
    try:poly=visit(ast.parse(text.replace('^','**'),mode='eval').body)
    except SyntaxError as error:raise ValueError('Malformed minimal polynomial')from error
    if not poly or max(poly)!=degree:raise ValueError('Minimal polynomial degree mismatch')
    leading=poly[degree]
    return [poly.get(k,Fraction(0))/leading for k in range(degree,-1,-1)]


def rows(value,count,degree):
    if not isinstance(value,list):raise ValueError('Sparse polynomial row required')
    previous=None;out=[]
    for term in value:
        if not isinstance(term,list)or len(term)!=2:raise ValueError('Malformed sparse term')
        m,c=term
        if not isinstance(m,list)or len(m)!=count or any(type(e)is not int or e<0 for e in m):
            raise ValueError('Malformed monomial or variable order')
        key=tuple(m)
        if previous is not None and key<=previous:raise ValueError('Sorted unique monomials required')
        previous=key
        if not isinstance(c,list)or not 1<=len(c)<=degree:raise ValueError('Malformed descending ANP coefficient')
        coeff=[rational(v)for v in c]
        if not coeff[0]:raise ValueError('Leading zero or zero sparse coefficient')
        out.append((key,coeff))
    return out


def validate(reconstruction,original):
    if not isinstance(reconstruction,dict)or not isinstance(original,dict):raise ValueError('Saved system objects required')
    r=reconstruction
    required=('variables','native_variables','original_variables','active_indices','field','selected_real_embedding',
              'original_scalar_map','point_map','equations','elimination_steps','euclidean_scale','original_system_sha256')
    if any(k not in r for k in required):raise ValueError('Incomplete saved reconstruction schema')
    old=identifiers(r['original_variables']);names=identifiers(r['variables']);native=identifiers(r['native_variables'])
    active=r['active_indices']
    if (not isinstance(active,list)or any(type(i)is not int or not 0<=i<len(old)for i in active)
        or active!=sorted(set(active))or [old[i]for i in active]!=names or len(native)!=len(names)):
        raise ValueError('Reduced/native variable order mismatch')
    if original.get('variables')!=old or original.get('field')!=r['field']:
        raise ValueError('Original field or scalar order mismatch')
    field=r['field'];degree=field.get('degree')
    if type(degree)is not int or degree<1 or field.get('coefficient_encoding')!=ENCODING:
        raise ValueError('Unknown saved coefficient schema')
    embedding=r['selected_real_embedding'];modulus=None
    if degree==1:
        if field.get('domain')!='QQ'or embedding is not None:raise ValueError('QQ embedding mismatch')
    else:
        if (not isinstance(embedding,dict)or embedding.get('degree')!=degree
            or embedding.get('selected_expression')!=field.get('selected_generator')
            or not isinstance(field.get('selected_generator'),str)or not field['selected_generator']):
            raise ValueError('Selected primitive-field descriptor mismatch')
        theta=identifiers([embedding.get('variable')])[0]
        if theta in set(old)|set(names)|set(native):raise ValueError('Coefficient variable collision')
        interval=embedding.get('interval')
        if not isinstance(interval,list)or len(interval)!=2 or rational(interval[0])>=rational(interval[1]):
            raise ValueError('Ordered exact embedding interval required')
        modulus=minpoly(field.get('minimal_polynomial'),'_x',degree)
        if modulus!=minpoly(embedding.get('minimal_polynomial'),theta,degree):
            raise ValueError('Selected embedding minimal polynomial differs')
    count=len(names)
    if not isinstance(r['equations'],list):raise ValueError('Equation list required')
    equations=[rows(p,count,degree)for p in r['equations']]
    if not isinstance(r['original_scalar_map'],list)or len(r['original_scalar_map'])!=len(old):raise ValueError('Incomplete scalar reconstruction')
    for p in r['original_scalar_map']:rows(p,count,degree)
    labels=[]
    if not isinstance(r['point_map'],list):raise ValueError('Point reconstruction list required')
    for pair in r['point_map']:
        if not isinstance(pair,list)or len(pair)!=2:raise ValueError('Malformed point reconstruction')
        label,point=pair;labels.append(label)
        if not isinstance(point,list)or len(point)!=3:raise ValueError('Three point coordinates required')
        for p in point:rows(p,count,degree)
    if len(set(labels))!=len(labels):raise ValueError('Duplicate point label')
    if not isinstance(r['elimination_steps'],list)or not isinstance(r['euclidean_scale'],list)or len(r['euclidean_scale'])!=3:
        raise ValueError('Missing saved affine reconstruction or scale')
    return equations,modulus


def scalar(coeff):
    terms=[]
    for i,c in enumerate(coeff):
        power=len(coeff)-i-1
        if c:terms.append('('+str(c)+')'+('*theta'+('^'+str(power)if power>1 else '')if power else ''))
    return '('+'+'.join(terms)+')'if terms else '0'


def render(reconstruction,original):
    equations,modulus=validate(reconstruction,original)
    names=['x'+str(i)for i in range(len(reconstruction['variables']))]
    def polynomial(row):
        return '+'.join(scalar(c)+''.join('*'+v+('^'+str(e)if e>1 else '')for v,e in zip(names,m)if e)for m,c in row)or'0'
    lines=['// Exact retained reduced ideal; no new elimination, saturation or field construction.',
           '// Original reconstruction and selected real embedding remain in reconstruction.json.',
           'ring localring='+('(0,theta)'if modulus is not None else '0')+',('+','.join(names)+'),dp;']
    if modulus is not None:lines.append('minpoly='+scalar(modulus)+';')
    lines+=['option(redSB); option(prot);','ideal inputideal=\n'+',\n'.join(map(polynomial,equations or [[]]))+';',
            'print("BEGIN_EXACT_STD");','ideal resultbasis=slimgb(inputideal);',
            'print("BEGIN_BASIS");','print(resultbasis);','print("END_BASIS");',
            'print("DIMENSION");','dim(resultbasis);','print("QUOTIENT_DIMENSION");','vdim(resultbasis);',
            'print("END_EXACT_STD");','quit;','']
    return '\n'.join(lines),dict(schema='retained-exact-native-render-v1',algorithm='direct slimgb',order='dp',
        reduced_basis=True,native_variables=names,parent_variables=reconstruction['native_variables'],
        original_active_variables=reconstruction['variables'],coefficient_parameter='theta'if modulus else None,
        embedding_variable=reconstruction['selected_real_embedding']['variable']if modulus else None,
        monic_modulus=[str(c)for c in modulus]if modulus else None,rows=len(equations),terms=sum(map(len,equations)),
        field_degree=reconstruction['field']['degree'],field_rebuilds=0,source_eliminations=0,solver_calls=0)


def basis_syntax(text,names,algebraic):
    """Allow only polynomial text and exact coefficient-field arithmetic.

    This is a code-injection boundary, not an ideal or root replay. The trusted
    native producer supplies the coefficient-field semantics of divisions.
    """
    allowed=set(identifiers(names))|({'theta'}if algebraic else set())
    def visit(node):
        if isinstance(node,ast.Constant)and type(node.value)is int:return set()
        if isinstance(node,ast.Name)and node.id in allowed:return {node.id}
        if isinstance(node,ast.UnaryOp)and isinstance(node.op,(ast.UAdd,ast.USub)):return visit(node.operand)
        if isinstance(node,ast.BinOp):
            if isinstance(node.op,ast.Pow):
                if not isinstance(node.right,ast.Constant)or type(node.right.value)is not int or node.right.value<0:
                    raise ValueError('Native polynomial requires nonnegative literal powers')
                return visit(node.left)
            if isinstance(node.op,(ast.Add,ast.Sub,ast.Mult,ast.Div)):
                left,right=visit(node.left),visit(node.right)
                if isinstance(node.op,ast.Div)and right-{'theta'}:
                    raise ValueError('Native polynomial divides by a coordinate')
                return left|right
        raise ValueError('Unsupported native basis syntax')
    if not isinstance(text,str)or not text.strip():raise ValueError('Missing native basis')
    try:node=ast.parse('('+text.replace('^','**')+')',mode='eval').body
    except SyntaxError as error:raise ValueError('Malformed native basis')from error
    rows=node.elts if isinstance(node,ast.Tuple)else[node]
    if not rows:raise ValueError('Missing native basis rows')
    for row in rows:visit(row)
    return len(rows)


def render_fglm(reconstruction,original,basis):
    """Change only monomial order of a trusted complete finite quotient basis."""
    _,modulus=validate(reconstruction,original)
    names=['x'+str(i)for i in range(len(reconstruction['variables']))]
    basis_syntax(basis,names,modulus is not None)
    coefficient='(0,theta)'if modulus is not None else'0'
    def ring(name,order):
        lines=['ring '+name+'='+coefficient+',('+','.join(names)+'),'+order+';']
        if modulus is not None:lines.append('minpoly='+scalar(modulus)+';')
        return lines
    lines=['// Same complete ideal, coefficient field and ordered coordinates; dp to lp.']
    lines+=ring('degreering','dp')+['option(redSB); option(prot);','ideal savedbasis=',basis.strip()+';',
        'for(int i=1;i<=size(savedbasis);i++){if(savedbasis[i]!=0){savedbasis[i]=savedbasis[i]/leadcoef(savedbasis[i]);}}',
        'attrib(savedbasis,"isSB",1);']+ring('lexring','lp')+[
        'print("BEGIN_EXACT_FGLM");','ideal resultbasis=fglm(degreering,savedbasis);',
        'print("BEGIN_BASIS");','print(resultbasis);','print("END_BASIS");',
        'print("DIMENSION");','dim(resultbasis);','print("QUOTIENT_DIMENSION");','vdim(resultbasis);',
        'print("END_EXACT_FGLM");','quit;','']
    return '\n'.join(lines)


def parse_output(text,variable_count,stage='direct'):
    """Same strict terminal protocol, generalized to the bound ring dimension."""
    errors=[s for s in text.splitlines()if s.lstrip().startswith('?')or re.search(r'(?i)\b(segmentation fault|bus error|assertion failed|fatal error)\b',s)]
    if errors:raise ValueError('Native diagnostic: '+'; '.join(errors[:4]))
    if stage not in ('direct','lex'):raise ValueError('Unknown native stage')
    tag='STD'if stage=='direct'else'FGLM'
    markers=['BEGIN_EXACT_'+tag,'BEGIN_BASIS','END_BASIS','DIMENSION','QUOTIENT_DIMENSION','END_EXACT_'+tag];spans=[]
    for marker in markers:
        found=list(re.finditer(r'(?m)^'+marker+r'[ \t]*$',text))
        if len(found)!=1:raise ValueError('Missing or duplicate marker '+marker)
        spans.append(found[0].span())
    if any(a[1]>b[0]for a,b in zip(spans,spans[1:])):raise ValueError('Out-of-order native result markers')
    basis=text[spans[1][1]:spans[2][0]].strip()
    if not basis:raise ValueError('Empty native basis payload')
    def integer(a,b):
        raw=text[spans[a][1]:spans[b][0]]
        if re.fullmatch(r'\s*-?\d+\s*',raw)is None:raise ValueError('Malformed native dimension')
        return int(raw)
    dimension,quotient=integer(3,4),integer(4,5)
    if (not -1<=dimension<=variable_count or quotient < -1 or (dimension==-1 and quotient!=0)
        or (dimension==0 and quotient<=0)or(dimension>0 and quotient!=-1)):
        raise ValueError('Inconsistent dimension/quotient metadata')
    return dict(dimension=dimension,quotient_dimension=quotient,basis=basis+'\n')
