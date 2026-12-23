"""Recognize and test return of a transported frame on a complete labeled frontier."""
import json
from pathlib import Path
import subprocess
from time import monotonic

HERE=Path(__file__).resolve().parent


def recognize(engine,faces,model):
    try:
        contacts,cosine,_,vertices=engine.rotation(faces,model,True)
    except ValueError:
        return None
    if len(contacts)<3 or not set(vertices)<=set(model['core']):
        return None
    return dict(contacts=contacts,outgoing=cosine,frame_vertices=vertices)


def sources(engine,model,cpp,cycle):
    # Build the same local rigid motion used by v14, with the symbols verified
    # by rotation(). Replace its five nested loops with bounded general cycles.
    prefix=cpp.split('int main(int argc,')[0]
    prefix=engine.replace_once(prefix,'void geometry(S u','I outgoing_cos;\nvoid geometry(S u')
    mark='S si=clamp(-C(2)*K*sj/den,-1,1);'
    cosine=cycle['outgoing']
    prefix=engine.replace_once(prefix,mark,mark+f'\n if(finite({cosine}))outgoing_cos=I({cosine});')
    defines='\n'.join(f'#define {name} {v}' for name,v in
                      zip(('V0','V1','V2','VS'),cycle['frame_vertices']))
    tail=engine.smooth_search_text(engine.FRAME_PARTS[0].read_text())
    tail=engine.replace_once(tail,' const int splits=8;',
                            ' I side=y*st-z*ct;\n const int splits=8;')
    tail=engine.replace_once(tail,'  for(int mode:{-1,1}){','  for(int mode:{-1,1}){\n'
                             '   if(finite(side) && ((mode>0 && side.u<0)||(mode<0 && side.l>0)))continue;')
    clock_source="""static double frame_seconds=0;
static chrono::steady_clock::time_point frame_start;
static bool frame_timed_out=false;
static bool frame_expired(){
 if(!frame_timed_out && frame_seconds>0)
  frame_timed_out=chrono::duration<double>(chrono::steady_clock::now()-frame_start).count()>=frame_seconds;
 return frame_timed_out;
}
"""
    tail=engine.replace_once(tail,'int main(int argc,char**argv){',
                            clock_source+'#include "frame_cycle.hpp"\nint main(int argc,char**argv){')
    tail=engine.replace_once(tail,' if(argc!=7)return 2;',""" if(argc!=7 && argc!=8)return 2;
 frame_start=chrono::steady_clock::now();
 if(argc==8){frame_seconds=stod(argv[7]);if(!isfinite(frame_seconds)||frame_seconds<0)return 2;}
 uint64_t unvisited=0;""")
    tail=engine.replace_once(tail,' while(src>>cell.iu>>cell.it>>cell.word>>cell.level>>cell.x>>cell.y){',
                             ' while(src>>cell.iu){\n  if(!(src>>cell.it>>cell.word>>cell.level>>cell.x>>cell.y))return 2;')
    tail=engine.replace_once(tail,'  if(grid>cell.level)return 2;',"""  if(cell.iu<0||cell.iu>1||cell.it<0||cell.it>1||cell.word<0||cell.word>7||cell.level<grid||cell.level>44
     ||cell.x>=(1ULL<<cell.level)||cell.y>=(1ULL<<cell.level))return 2;
  if(frame_expired()){cells.push_back({cell,-2});++unvisited;continue;}""")
    tail=engine.replace_once(tail,'if(g<0){local++;continue;}','if(g==-1){local++;continue;}')
    tail=engine.replace_once(tail,'if(!groups[g].supported){rejected++;continue;}',
                            'if(g>=0 && !groups[g].supported){rejected++;continue;}')
    tail=engine.replace_once(tail,'order!=5',f"order!={len(cycle['contacts'])}")
    start=tail.index(' uint64_t cycles=0,pass=0;bool stopped=false;int anchor=0;')
    end=tail.index(' uint64_t kept=0,rejected=0,local=0;',start)
    tail=tail[:start]+''' CycleChecks checks;
 if(unvisited || frame_expired()){
  // Unseen groups may support any locally possible region. Keep every such cell.
  for(auto& g:groups)g.supported=true;
 }else checks=check_frame_cycle(groups,back,order,cap,frame_expired);
 const auto cycles=checks.cycles,pass=checks.witnesses;
 const bool stopped=checks.limited!=0 || frame_timed_out;
'''+tail[end:]
    tail=engine.replace_once(tail,r'<<",\"cycles_examined\":"',
                 r'<<",\"local_unvisited\":"<<unvisited<<",\"time_limited\":"<<(frame_timed_out?"true":"false")<<",\"limited_groups\":"<<checks.limited<<",\"transitions\":"<<checks.transitions<<",\"cycles_examined\":"')
    return {'frame.cpp':'#include <iomanip>\n#include <map>\n'+defines+'\n'+engine.height_chart(prefix)+tail,
            'frame_cycle.hpp':(HERE/'frame_cycle.hpp').read_text()}


def filter_frontier(engine,out,source,levels,programs,prefix,steps,deadline):
    """Allow group exclusion only on the complete unrestricted labeled frontier."""
    left=deadline-monotonic() if deadline else None
    if not levels or 'frame' not in programs or min(levels)<8 or (left is not None and left<1):
        return source,levels,[],[]
    order=len(json.loads((out/'model.json').read_text())['frame_cycle']['contacts'])
    cells=[tuple(map(int,row.split())) for row in source.read_text().splitlines()]
    if (len(cells)!=sum(levels.values()) or any(len(cell)!=6 for cell in cells)):
        raise ValueError('Mismatched frame source records')
    grid=min(min(levels),11)
    while grid and len({(a,b,w,x>>(k-grid),y>>(k-grid)) for a,b,w,k,x,y in cells})>384:
        grid-=1
    result=out/(prefix+'-frame.tsv')
    temp=result.with_suffix('.partial')
    journal=result.with_suffix('.json')
    temp_journal=journal.with_suffix('.partial.json')
    cmd=[programs['frame'],source,temp,temp_journal,str(grid),str(order),'1500000']
    start=monotonic()
    left=deadline-start if deadline else None
    if left is not None:
        if left<.1:return source,levels,[],[]
        # Leave time for writing the untouched suffix and the native journal.
        cmd.append(str(left-min(1.,left*.2)))
    try:
        subprocess.run(cmd,check=True,timeout=left)
    except subprocess.TimeoutExpired:
        # A killed process has no complete, checked journal. Every source cell stays open.
        temp.unlink(missing_ok=True);temp_journal.unlink(missing_ok=True)
        return source,levels,[dict(method='frame',completed=False,reason='hard timeout before commit',
                                   retained=len(cells),seconds=monotonic()-start)],[]
    data=json.loads(temp_journal.read_text())
    updated=engine.frontier_info(temp)
    if (sum(levels.values())!=data['local']+data['frame_excluded']+data['retained']
            or sum(updated.values())!=data['retained']):
        raise ValueError('Incomplete frame frontier accounting')
    unseen=data['local_unvisited']
    if not 0<=unseen<=data['retained']:
        raise ValueError('Invalid unvisited frame count')
    if unseen:
        if not data['time_limited'] or data['frame_excluded'] or data['transitions'] or data['cycles_examined']:
            raise ValueError('Cycle exclusions require the complete local frontier')
        # The unobserved suffix is copied unchanged; no incomplete observation can erase it.
        with temp.open() as handle:
            for _ in range(data['retained']-unseen):next(handle)
            for expected,row in zip(cells[-unseen:],handle,strict=True):
                if tuple(map(int,row.split()))!=expected:
                    raise ValueError('Unobserved frame suffix changed')
    temp.replace(result)
    data.update(method='frame',completed=not data['time_limited'],seconds=monotonic()-start,arguments=cmd[4:],
                input=source.name,input_sha256=engine.file_hash(source),output=result.name,
                output_sha256=engine.file_hash(result))
    engine.write(journal,data)
    return result,updated,[data],[result,journal]
