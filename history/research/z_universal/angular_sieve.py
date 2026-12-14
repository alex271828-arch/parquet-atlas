"""Screen unrooted five-word angular maps with no catalogue inputs."""
import argparse
from pathlib import Path
import os, shlex, subprocess
from tempfile import TemporaryDirectory
from multiprocessing import get_context
from angular import GROWTH, phase, CoreTopology, StarCache, valid, five, load_maps, dump_maps, summary
from angular_support import viable
from seven import finish
from collections import Counter


def preliminary(c):
    t=CoreTopology(c)
    assert five(t) and all(3<=len(s)<=5 for s in t.stars)
    assert not finish.wheels.wheels(t) and finish.fuse(c)==c and finish.bevels.suppress(c)==c
    if not valid(t):
        return 'local fold conflict'


def test(b):
    if not viable(b, require_z=False):
        return 'excluded'
    return 'Z possible' if viable(b) else 'without Z only'


def run(folder, workers, verify=False):
    phase.install()
    maps=sorted(load_maps(folder/'raw.json.gz'))
    finish.cache=StarCache()
    finish.preliminary=preliminary
    with TemporaryDirectory() as tmp:
        finish.replay.BIN=Path(tmp)/'links'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++20','-DZ_LINK_DEPTH=200',
                        GROWTH/'link_boxes.cpp','-o',finish.replay.BIN],check=True)
        with get_context('fork').Pool(workers) as pool:
            opts=argparse.Namespace(verify_only=verify,replay=False)
            kept,_=finish.screening(maps,folder,pool,opts)
            result=dict(zip(sorted(kept),pool.imap(test,sorted(kept),chunksize=2),strict=True))
    for file,labels in [('bases',('Z possible','without Z only')),('z-bases',('Z possible',))]:
        data={b for b,v in result.items() if v in labels}
        path=folder/(file+'.json.gz')
        if verify:assert data==load_maps(path)
        else:dump_maps(path,data)
    if not verify:
        summary(folder/'support.json',dict(raw=len(maps),screened=len(kept),support=Counter(result.values())))

if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    run(a.folder,a.workers,a.verify)
