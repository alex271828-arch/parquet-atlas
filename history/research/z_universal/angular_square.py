"""Break ties in the angular collar at an isolated rectangle.
All rectangles have the four identical links 43333. Choose the marked
one and its orientation to minimize its tuple of adjacent collar IDs.
"""
def replace(s,old,new):
    assert s.count(old)==1, old
    return s.replace(old,new)

check=r'''
// Every R is isolated, every one of its vertices has cyclic word 43333.
// Hence the root rectangle may be chosen and oriented to minimize the
// ordered list of its neighbours' collar families over all eight readings
// of every rectangle. Until the first differing entry is determined a
// comparison cannot prune. The root is the first four added vertices.
bool least1782(State &s,Work &a){
    if (root_family!=0) throw runtime_error("expected reduced 1782 root only");
    int z[4];
    for (int i=0;i<4;i++){
        int path=a.path_id[s.twin[first_d[i]]];
        a.nextside[path]=i;
        z[i]=a.finished[path];
    }
    if (z[0]<0) return true;
    auto against=[&](int d) {
        int w[4];
        for (int i=0;i<4;i++){
            w[i]=a.finished[a.path_id[s.twin[d]]];
            d=next_d[s.twin[d]];
        }
        for (int k=0;k<4;k++)
            for (int dir:{1,-1})
                for(int i=0;i<4;i++){
                    int b=w[(k+dir*i+4)%4];
                    if (z[i]<0 || b<0 || z[i]<b) break;
                    if (z[i]>b) return false;
                }
        return true;
    };
    if (!against(first_d[0])) return false;
    for(int f=0;f<a.faces;f++)
        if (a.finished[f]==0 && f!=a.path_id[first_d[0]] && !against(a.head[f]))
                return false;
    return true;
}
'''
def patch(s):
    s=replace(s,'int edges[5];','int edges[5], finished[max_darts], nextside[max_darts];')
    s=replace(s,'bool scan(State &s, Work &a) {',check+'\nbool scan(State &s, Work &a) {')
    s=replace(s,'bool is_open = s.twin[a.edges[n - 1]] < 0;', '''bool is_open = s.twin[a.edges[n - 1]] < 0;
                a.finished[a.faces]=is_open?-1:r.family;
                a.nextside[a.faces]=4;''')
    s=replace(s,'if (!scan(s, a))','if (!scan(s, a) || !least1782(s,a))')
    s=replace(s,'int best = -1, best_count','int top=1000000;\n    int best = -1, best_count')
    s=replace(s,'if (n >= best_count)\n            continue;', '')
    s=replace(s,'if (n >= best_count)\n                break;', '')
    s=replace(s,'if (n < best_count) {','''int iR=min(a.nextside[a.path_id[d]],a.nextside[a.path_id[next_d[d]]]);
        int score=1024*iR+n;
        if(n==1) score-=10000;
        if (score < top) {
            top=score;''')
    return s

