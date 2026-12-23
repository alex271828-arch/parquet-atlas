"""Build a local signed-height test inside the inherited angular subdivision loop."""
from pathlib import Path

HERE=Path(__file__).resolve().parent


def cover_with_height(engine,cpp):
    # Both coordinate systems use the same chart, representative inequalities,
    # panel reconstruction and embedding tests. mode=0 is the original chart.
    cpp=engine.replace_once(cpp,'template<class S> struct Chart {',
                            '#include "height_contract.hpp"\ntemplate<class S> struct Chart {')
    cpp=engine.replace_once(cpp,'void geometry(S u,S t,bool iu,bool it,int word){',
             'I source_cos,source_sin,height_bound; int mode=0;bool second_lift=false;\nvoid geometry(S u,S t,bool iu,bool it,int word){')
    cpp=engine.replace_once(cpp,'5,2,14,4,24})know(k);','5,2,14,4})know(k);if(!mode)know(24);')
    cpp=engine.replace_once(cpp,'\n known=0;\n','\n height_bound=I(t);\n known=0;\n')
    cpp=engine.replace_once(cpp,'if(seconds&&visits%128==0&&','if(seconds&&')
    twin=' P[17]=twin(P[9],P[10],P[24],(word&1)?1:-1);'
    cpp=engine.replace_once(cpp,twin,' if(mode){\n'+(HERE/'height_geometry.cpp.in').read_text()+'\n }else{'+twin+'}')
    other_twin=' P[23]=twin(P[16],P[15],P[24],(word&2)?-1:1);'
    cpp=engine.replace_once(cpp,other_twin,' if(!mode||!second_lift)'+other_twin)
    closing=' if(target.l>1||target.u<1)throw Empty{};'
    cpp=engine.replace_once(cpp,closing,closing+'\n if constexpr(is_same_v<S,J>) if(mode)height_bound=closure_height(t,target);')
    cpp=engine.replace_once(cpp,'int main(int argc,char** argv){',
                            '#include "height_test.hpp"\nint main(int argc,char** argv){')
    cpp=engine.replace_once(cpp,' uint64_t initial=todo.size(),',
                            ' HeightTest heights;heights.constants();if(bad)return 2;\n uint64_t initial=todo.size(),')
    start_test='  bool poss=simple.admissible'
    cpp=engine.replace_once(cpp,start_test,
       '  int cell_limit=b.level==44?limit:min(limit,max(4,b.level-8));\n'+start_test)
    cpp=cpp.replace('b.word,ws,limit);','b.word,ws,cell_limit);')
    reject='  if(!poss){++excluded;continue;}'
    cpp=engine.replace_once(cpp,reject,
        '  if(poss && b.level>=8 && (!(b.level%2) || b.level==depth))\n'
        '   poss=heights.possible(b,u,h,ws,sizeof(next_vertices)/sizeof(*next_vertices));\n'+reject)
    cpp=engine.replace_once(cpp,r'<<",\"deepest\":"',
                            r'<<",\"height_tested\":"<<heights.tested<<",\"height_excluded\":"<<heights.excluded<<",\"second_height_tested\":"<<heights.second_tested<<",\"deepest\":"')
    from strip.terminal import pending_first
    cpp=pending_first(cpp,engine.replace_once)
    return {'cover.cpp':cpp,**{name:(HERE/name).read_text() for name in
                              ('height_contract.hpp','height_test.hpp')}}
