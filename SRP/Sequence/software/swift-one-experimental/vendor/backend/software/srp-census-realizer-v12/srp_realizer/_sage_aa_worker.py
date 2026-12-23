"""Standalone inert-protocol Sage AA worker; never imports project/SymPy code."""
import json
import sys
from math import gcd

from sage.all import AA, QQ, PolynomialRing

PROTOCOL='srp-sage-aa-v1'
MAX_BYTES=16*1024**2
MAX_NODES=200000
MAX_BITS=16384
MAX_DEGREE=512
MAX_REFERENCES=1000000
if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(5000)  # Covers MAX_BITS; larger integer input remains rejected.


def children(node):
    if node[0] in ('Add','Mul'):return node[1]
    if node[0] in ('PowInteger','Sqrt'):return (node[1],)
    return ()


def check_node(node,index):
    integer=lambda x:type(x) is int and x.bit_length()<=MAX_BITS
    if not isinstance(node,list) or not node:raise ValueError('node')
    tag=node[0]
    if tag=='Q':
        if len(node)!=3 or not integer(node[1]) or not integer(node[2]) or node[2]<=0:raise ValueError('rational')
    elif tag in ('Add','Mul'):
        if len(node)!=2 or not isinstance(node[1],list) or len(node[1])<2:raise ValueError('operation')
    elif tag=='PowInteger':
        if len(node)!=3 or not integer(node[2]) or abs(node[2])>1048576:raise ValueError('power')
    elif tag=='Sqrt':
        if len(node)!=2:raise ValueError('sqrt')
    elif tag=='Root':
        if (len(node)!=3 or not isinstance(node[1],list) or not 2<=len(node[1])<=MAX_DEGREE+1 or
                not all(integer(x) for x in node[1]) or node[1][0]<=0 or
                type(node[2]) is not int or not 0<=node[2]<len(node[1])-1):raise ValueError('root')
    else:raise ValueError('tag')
    if any(type(x) is not int or not 0<=x<index for x in children(node)):raise ValueError('reference')
    return len(children(node))+(len(node[1]) if tag=='Root' else 0)


class State:
    def __init__(self):
        self.nodes=[];self.values={};self.roots={};self.context=None;self.request=0;self.references=0
        self.ring=PolynomialRing(QQ,'selected_root')

    def evaluate(self,root):
        # Only target ancestors are evaluated. Irrelevant decoded-domain nodes
        # in a transferred prefix cannot poison an independent valid query.
        pending=[(root,False)]
        while pending:
            index,ready=pending.pop()
            if index in self.values:continue
            node=self.nodes[index]
            if not ready:
                pending.append((index,True))
                pending.extend((child,False) for child in children(node) if child not in self.values)
                continue
            tag=node[0]
            if tag=='Q':value=AA(QQ(node[1])/QQ(node[2]))
            elif tag=='Add':
                value=AA(0)
                for child in node[1]:value=value+self.values[child]
            elif tag=='Mul':
                value=AA(1)
                for child in node[1]:value=value*self.values[child]
            elif tag=='PowInteger':
                base=self.values[node[1]]
                if node[2]<0 and base==0:raise ValueError('zero denominator')
                value=AA(1) if node[2]==0 else base**node[2]
            elif tag=='Sqrt':
                base=self.values[node[1]]
                if base<0:raise ValueError('negative radicand')
                value=base.sqrt()
            else:
                coefficients=tuple(node[1])
                if coefficients not in self.roots:
                    polynomial=self.ring(list(reversed(coefficients)))
                    self.roots[coefficients]=sorted(polynomial.roots(ring=AA,multiplicities=False))
                if not 0<=node[2]<len(self.roots[coefficients]):raise ValueError('nonreal root index')
                value=self.roots[coefficients][node[2]]
            if value.parent() is not AA:raise ValueError('nonreal value')
            self.values[index]=value
        return self.values[root]

    def answer(self,message):
        if not isinstance(message,dict) or message.get('protocol')!=PROTOCOL:raise ValueError('protocol')
        for key in ('token','context'):
            if (not isinstance(message.get(key),str) or len(message[key])!=32 or
                    any(c not in '0123456789abcdef' for c in message[key])):raise ValueError('token')
        if type(message.get('request')) is not int or message['request']!=self.request+1:raise ValueError('sequence')
        if self.context is not None and self.context!=message['context']:raise ValueError('context')
        operation=message.get('operation')
        if operation not in ('sign','export'):raise ValueError('operation')
        delta=message.get('nodes');offset=message.get('offset');root=message.get('root')
        if (type(offset) is not int or offset!=len(self.nodes) or not isinstance(delta,list) or
                len(self.nodes)+len(delta)>MAX_NODES or type(root) is not int or
                not 0<=root<len(self.nodes)+len(delta)):raise ValueError('prefix')
        references=self.references
        for i,node in enumerate(delta,offset):
            references+=check_node(node,i)
            if references>MAX_REFERENCES:raise ValueError('reference count')
        self.nodes.extend(delta);self.references=references
        self.context=message['context'];self.request=message['request']
        value=self.evaluate(root)
        reply=dict(protocol=PROTOCOL,token=message['token'],context=self.context,
                   request=self.request,root=root,status='ok',operation=operation,
                   node_count=len(self.nodes),evaluated_nodes=len(self.values))
        if operation=='sign':reply['sign']=0 if value==0 else 1 if value>0 else -1
        else:reply['value']=self.export(value)
        return reply

    def export(self,value):
        polynomial=value.minpoly()
        if polynomial.degree()>MAX_DEGREE:raise ValueError('export degree')
        if polynomial.degree()==1:
            rational=-polynomial[0]/polynomial[1]
            numerator,denominator=int(rational.numerator()),int(rational.denominator())
            if max(abs(numerator).bit_length(),denominator.bit_length())>MAX_BITS:raise ValueError('export coefficient')
            return ['Q',numerator,denominator]
        coefficients=list(reversed(polynomial.list()));denominator=1
        for coefficient in coefficients:
            d=int(coefficient.denominator());denominator=denominator*d//gcd(denominator,d)
        integers=[int(c*denominator) for c in coefficients]
        content=0
        for coefficient in integers:content=gcd(content,coefficient)
        if integers[0]<0:content=-content
        integers=[coefficient//content for coefficient in integers]
        if any(abs(c).bit_length()>MAX_BITS for c in integers):raise ValueError('export coefficient')
        roots=sorted(polynomial.roots(ring=AA,multiplicities=False))
        # Exact AA equality identifies the embedding. No approximate conjugate
        # selection or numerical nearest-root operation is used here.
        selected=[i for i,root in enumerate(roots) if root==value]
        if len(selected)!=1:raise ValueError('export embedding')
        return ['Root',integers,selected[0]]


def main():
    state=State()
    while True:
        raw=sys.stdin.buffer.readline(MAX_BYTES+1)
        if not raw:return
        message={}
        try:
            if len(raw)>MAX_BYTES or not raw.endswith(b'\n'):raise ValueError('request size')
            message=json.loads(raw)
            reply=state.answer(message)
        except BaseException as error:
            source=message if isinstance(message,dict) else {}
            reply=dict(protocol=PROTOCOL,token=source.get('token'),context=source.get('context'),
                       request=source.get('request'),root=source.get('root'),status='error',
                       operation=source.get('operation'),error=type(error).__name__)
            print(json.dumps(reply,separators=(',',':')),flush=True)
            return
        print(json.dumps(reply,separators=(',',':')),flush=True)


if __name__=='__main__':main()
