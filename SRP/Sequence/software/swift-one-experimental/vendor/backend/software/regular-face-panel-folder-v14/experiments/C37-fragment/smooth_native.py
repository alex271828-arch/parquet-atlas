"""Generate the signed-height form of the native strip chart."""
from pathlib import Path


def height_chart(code):
    angle='tie(ct,st)=circle(t,it);'
    assert code.count(angle)==1
    code=code.replace(angle,'')
    early='P[24]={cs60,ss60*ct,ss60*st};'
    assert code.count(early)==1
    code=code.replace(early,'')
    mark='P[15]={C(1)-cs60*cs108'
    insert='''
 S cos_d=(sq(t)-C(1))/C(2),Y=P[10][1],Z=P[10][2];
 S line=(cos_d-cs60*P[10][0])/ss60,Q=sq(Y)+sq(Z);
 // At zero projected radius the line-circle parametrization cannot select a point.
 if(!finite(Q)||Q.l<=0)throw Unknown{};
 S gap=rad(Q-sq(line));
 ct=(line*Y-C(smooth_mode)*gap*Z)/Q; st=(line*Z+C(smooth_mode)*gap*Y)/Q;
 if(!finite(ct)||!finite(st))throw Unknown{};
 if(I(ct).l>bridge_c.u||I(ct).u<bridge_c.l||I(st).l>bridge_s.u||I(st).u<bridge_s.l)throw Empty{};
 P[24]={cs60,ss60*ct,ss60*st};
 '''
    assert code.count(mark)==1
    code=code.replace(mark,insert+mark)
    old='P[17]=twin(P[9],P[10],P[24],(word&1)?1:-1);'
    assert code.count(old)==1
    code=code.replace(old,'''V U=P[10],V24=P[24];
 if(!finite(cos_d)||cos_d.u>=1)throw Unknown{};
 P[17]=mul(C(1)/pos(C(1)+cos_d),add(mul(cs60,add(U,V24)),mul(t/rad(C(2)*(C(1)-cos_d)),crossp(U,V24))));''')
    code=code.replace('void geometry(S u','int smooth_mode; I bridge_c,bridge_s;\nvoid geometry(S u')
    return code


def smooth_search_text(text):
    here=Path(__file__).resolve().parent
    start=text.index('auto v=observe(simple,u,t,cell);')
    stop=text.index('  if(v.empty||jv.empty)',start)
    text=text[:start]+'''auto v=smooth_motion(simple,jet,u,t,cell);auto jv=v;
'''+text[stop:]
    return text.replace('struct Group{',(here/'smooth_motion.cpp').read_text()+'\nstruct Group{')
