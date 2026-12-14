"""Enforce the exhausted trapezoid stars while growing the continuous hexagon rings."""
from flint import ctx
from parquet_c6_quad_rims import Station, TRI, read, OUT, save
from parquet_c10_dimer_cycle import verify_partition

Z=(3,3,6,6)


class OutsideArchive(Station):
    def __init__(self,row):
        super().__init__(row)
        for i,choices in enumerate(self.rows):
            replacements=[]
            for b,e,c,path in choices:
                if e==Z:
                    # The acute corners of this edge panel already have degree four.
                    # Its obtuse corners cannot have degree five by positive defect.
                    # A trivalent far end puts the whole body in the exhausted Z set.
                    path=tuple((labels,hinges,4) if hinges else (labels,hinges)
                               for labels,hinges in path)
                replacements.append((b,e,c,path))
            self.rows[i]=replacements


def run(number,limit,previous):
    from parquet_z_trivalent_totals import read
    angular=read('parquet-c6-quad-angular.json.gz')['rings'][number-1]
    st=OutsideArchive(angular)
    todo=[(i,previous['maximum']) for i in previous['undecided']]
    exclusions=list(map(tuple,previous['excluded']))
    kept=[]
    while todo:
        i,n=todo.pop()
        if not st.choices(i,n):
            exclusions.append((i,n))
        elif n==limit:
            kept.append(i)
        else:
            todo.extend(((2*i,2*n),(2*i+1,2*n)))
    verify_partition(exclusions+[(i,limit) for i in kept])
    result=dict(number=number,maximum=limit,excluded=exclusions,undecided=sorted(kept))
    save(OUT/f'parquet-c6-grown-outside-Z-{number}.json.gz',result)
    print(number,len(kept),sorted(kept)[:12],flush=True)


if __name__=='__main__':
    import sys
    number,limit=map(int,sys.argv[1:])
    sources=[r for f in OUT.glob('parquet-c6-quad-grown*.json.gz')
             for r in read(f.name) if r['number']==number and r['maximum']<=limit]
    with ctx.workprec(192):
        run(number,limit,max(sources,key=lambda r:r['maximum']))
