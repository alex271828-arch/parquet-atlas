"""Enumerate the angular candidates in a physical vertex shell after exact prescreens.

The output counts markings on one copy of each plantri graph, before quotienting
face words by graph symmetry. --candidates saves the complete surviving stream.
Each G row repeats ring size followed by vertex indices. Following M rows give
one mask per quadrilateral: 0 for a rectangle, otherwise bits at obtuse corners.
"""
import argparse
from itertools import product
import json
import re
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import networkx as nx

from parquet_decode_host import parse_host
from parquet_host_decorations import plantri_binary
from parquet_host_vertex_shell import trivalent_fold

HERE = Path(__file__).resolve().parent


def config(host):
    autos = list(nx.algorithms.isomorphism.GraphMatcher(host,host).isomorphisms_iter())
    out = [len(host),len(autos)]
    out.extend(sum(1 << v for v in host[u]) for u in host)
    out.extend(p[u] for p in autos for u in host)
    labels = []
    for a,b,c in product((60,90,108,120), repeat=3):
        value = trivalent_fold(a,b,c)
        if value not in labels:
            labels.append(value)
        out.append(labels.index(value))
    return ' '.join(map(str,out))


def run(args):
    host = parse_host(args.host)
    if not 4 <= args.vertices <= 5*len(host):
        raise ValueError("physical order must be between four and the host slot bound")
    residue,modulus=map(int,args.residue.split('/'))
    if not 0<=residue<modulus:
        raise ValueError("invalid plantri residue")
    with TemporaryDirectory() as d, plantri_binary(args.plantri) as plantri:
        folder = Path(d)
        binary = folder/'screen'
        subprocess.run(['c++','-O3','-std=c++17',str(HERE/'parquet_host_shell_screen.cpp'),
                        str(HERE/'parquet_icosa_archive.cpp'),'-o',str(binary)], check=True)
        if args.prefilter:
            # The plugin sees complete graph isomorphism types, before output.
            # It counts every type and only suppresses serialization.
            plugin = folder/'vertex_degree_filter.h'
            plugin.write_text(r'''#define FILTER shell_degree_filter
#define SUMMARY shell_degree_summary
static unsigned long long shell_total = 0;
static int shell_degree_filter(int nbtot, int nbop, int doflip) {
    ++shell_total;
    for (int i = 0; i < nv; ++i) if (degree[i] > 5) return 0;
    return 1;
}
static void shell_degree_summary(void) {
    fprintf(msgfile, "shell_total %llu\n", shell_total);
}
''')
            plantri = str(folder/'plantri')
            subprocess.run(['cc','-O3','-DPLUGIN="'+str(plugin)+'"',
                            str(HERE/'vendor/plantri55/plantri.c'),'-o',plantri],check=True)
        configuration = folder/'config'
        configuration.write_text(config(host))
        cmd = [str(binary),str(configuration)]
        if args.candidates:
            cmd.append(str(args.candidates))
        start = monotonic()
        command=[plantri,'-pc3m3f5h',str(args.vertices)]
        if modulus>1:
            command.append(args.residue)
        with subprocess.Popen(command,stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE) as graphs:
            try:
                result = subprocess.run(cmd,stdin=graphs.stdout,capture_output=True,check=True)
                diagnostic = graphs.stderr.read().decode()
                if graphs.wait():
                    raise RuntimeError('incomplete plantri stream: '+diagnostic)
            finally:
                graphs.stdout.close()
                if graphs.poll() is None:
                    graphs.terminate()
        counts = json.loads(result.stdout)
        if args.prefilter:
            if counts['graphs'] != counts['eligible']:
                raise ValueError('degree-filtered stream contained an ineligible graph')
            match = re.search(r'^shell_total (\d+)$',diagnostic,re.M)
            if match is None:
                raise ValueError('missing plantri total from degree filter')
            counts['graphs'] = int(match[1])
        if counts['raw_angular'] != sum(v for k,v in counts.items() if k not in ('graphs','eligible','raw_angular')):
            raise ValueError("inconsistent totals")
        report = dict(vertices=args.vertices,host_graph6=nx.to_graph6_bytes(host,header=False).strip().decode(),
                      elapsed_seconds=round(monotonic()-start,3),counts=counts,
                      scope="All labelled angular markings after necessary trivalent and side-length tests and exact host placement.")
        if modulus>1:
            report.update(residue=residue,modulus=modulus)
        if args.output:
            args.output.write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(report))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('host')
    p.add_argument('vertices',type=int)
    p.add_argument('--plantri')
    p.add_argument('--candidates',type=Path)
    p.add_argument('--prefilter',action='store_true',help='suppress degree-ineligible output within plantri')
    p.add_argument('--residue',default='0/1',help='enumerate this plantri residue (for example 2/6)')
    p.add_argument('-o','--output',type=Path)
    run(p.parse_args())
