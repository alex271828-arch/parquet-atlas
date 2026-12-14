"""Parallel growth for terminal maps only. The full census is parallel.py."""
import json
import shutil
import parallel


def edit(path, changes):
    s = path.read_text()
    for a,b in changes:
        if s.count(a) != 1:
            raise RuntimeError(f"Missing hook {a!r} in {path}")
        s = s.replace(a,b)
    path.write_text(s)


def prepare(folder):
    shutil.copy(parallel.HERE/'rank.hpp',folder/'rank.hpp')
    edit(folder/'metric.hpp',[('bool side_lengths(', '#include "rank.hpp"\nbool side_lengths('),
                            ('    return true;', '''    if (!terminal_rank::possible(s,a,find,strict,count)) {
        if (a.count) ++patch_rejects;
        else ++whole_rejects;
        return false;
    }
    return true;''')])
    edit(folder/'parallel.cpp',[
        ('struct Totals {','struct Totals {\n    uint64_t early = 0, final_rank = 0;'),
        ('    r.nodes += nodes;', '''    r.early += patch_rejects;
    r.final_rank += whole_rejects;
    patch_rejects=whole_rejects=0;
    r.nodes += nodes;'''),
        ('    uint64_t work = 0, maps = 0;', '    uint64_t work = 0, maps = 0, early = 0, final_rank = 0;'),
        ('        work += r.nodes;', '''        early += r.early;
        final_rank += r.final_rank;
        work += r.nodes;'''),
        ("<< r.rejects <<", "<< r.rejects << ' ' << r.early << ' ' << r.final_rank <<"),
        ('    cerr << "{', r'''    cerr << "{\"terminal_only\":true,\"patch_rejects\":" << early
         << ",\"whole_rejects\":" << final_rank << ",''')])


def build(folder):
    parallel.bundle(folder)
    prepare(folder)


def collect(folder,d,out):
    stats=json.loads((folder/f"d{d}.stats").read_text())
    log=[l.split() for l in (folder/f"d{d}.log").read_text().splitlines()]
    if not stats.get('terminal_only') or any(sum(int(r[i]) for r in log)!=stats[key]
            for i,key in [(9,'patch_rejects'),(10,'whole_rejects')]):
        raise ValueError("inconsistent terminal run")
    parallel.collect(folder,d,out,terminal=True)


if __name__=="__main__":
    parallel.main(build, collect, __doc__)
