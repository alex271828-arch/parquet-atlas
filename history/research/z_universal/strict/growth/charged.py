"""Terminal growth for d < 12. Begin at a pentagon if present, else a face on a 33333 apex."""
import parallel
from term_search import collect, edit, prepare
from run import charge


def order(row):
    w=row["fans"]
    if w[0][0]=="5" or "33333" in w:
        return 0, int(w[0][0]!="5"), -sum(map(charge,w)), sum(map(len,w)), tuple(w)
    return 1,


def build(folder):
    parallel.bundle(folder,order)
    prepare(folder)
    require_charged(folder)


def require_charged(folder):
    # The P and 33333 alternatives are recognized on the same cyclic words
    # both here and in the C++ input validator. A valence-five star with
    # j+5a=5 is necessarily the five-acute apex.
    edit(folder/"parallel.cpp", [
        ("lo > 12","lo > 11"),
        ("(sector[root[i][0]] == 90)", "(sector[root[i][0]] == 108 || any_of(root[i].begin(),root[i].end(),[](int w){return star[w].valence==5 && price[w].need[2]==5;}))")])
    edit(folder/"worker.hpp", [("        // Any two convex facets", """        bool has_R=false;
        for(int i=0;i<a.faces;++i) has_R |= sector[word[a.head[i]]]==90;
        if (!has_R) return;
        // Any two convex facets""")])


if __name__=="__main__":
    parallel.main(build,collect,__doc__)
