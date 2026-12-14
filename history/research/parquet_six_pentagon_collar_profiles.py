"""Necessary joint pentagon and trapezoid star counts for unknown six-pentagon PPs.

A pentagon counts a vertex of cyclic angle type S once. Adding over all six
pentagons counts it exactly S.count(5) times. On a given Z its first layer
constrains in one orientation all five corners of every visible pentagon.
It also gives the complete cyclic face types at every corner of Z.

All Z faces of the same body must fit the same global vertex multiset. Around
each oriented facet add the unit boundary directions. Equiangular facets and
parallelograms give zero; a trapezoid gives one unit vector along its bases.
Thus the number of trapezoids in a new map is at least two.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import product
import json

from parquet_host_frontier import dependencies
from parquet_six_pentagon_vertex_bounds import ROOT, UNITS, fits, shares
from parquet_small_z_4455_batch_balance import column as incidence_column
from parquet_small_z_pentagon_frontier import orientations, partial_pentagons
from parquet_small_z_shared_stars import FACE
from parquet_small_z_short_chain import patch


def canonical(seq):
    seq = tuple(seq)
    return min(s[j:]+s[:j] for s in (seq,seq[::-1]) for j in range(len(s)))


def residual(star):
    return 12-sum(UNITS[a] for a in star)


def shape(word):
    if len(word) == 3:
        return 'T'
    if len(word) == 5:
        return 'P'
    if 4 in word:
        return 'R'
    return 'A' if word[0]==word[2] else 'Z'


def z_corner_stars(fs):
    out=[]
    vr=fs[0][0]
    for j,x in enumerate(vr):
        incoming=vr[j-1]
        end=vr[(j+1)%4]
        previous=0
        star=[('Z',fs[0][1][j])]
        while incoming!=end:
            matches=[]
            for k,(ring,word) in enumerate(fs):
                if k==previous or x not in ring:
                    continue
                a=ring.index(x)
                before,after=ring[a-1],ring[(a+1)%len(ring)]
                if incoming in (before,after):
                    matches.append((k,after if incoming==before else before,(shape(word),word[a])))
            (previous,incoming,corner),=matches
            star.append(corner)
        out.append(canonical(star))
    return out


class Inventory:
    def __init__(self, exclude_q932=False, records=None, words=None):
        if records is None:
            records=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
        if words is None:
            words=dependencies()[0]
        rings={ring for row in records.values() if 'open' in row['closure_status'] and row['id']!='H381'
               and (not exclude_q932 or row['id']!='Q932')
               for ring in orientations(row['fans'])}
        stars={canonical((5,*fan)) for ring in rings for fan in ring}
        stars.update(canonical(s) for d in (3,4,5) for s in product((3,4,6),repeat=d) if residual(s)>0)
        self.stars=sorted(stars)
        self.ids={s:i for i,s in enumerate(self.stars)}
        self.multiplicity=[s.count(5) for s in self.stars]
        self.ordinary=[i for i,m in enumerate(self.multiplicity) if not m]
        self.res=[residual(s) for s in self.stars]

        def signature(ring):
            star_numbers=tuple(sorted(self.ids[canonical((5,*f))] for f in ring))
            return star_numbers
        self.profiles=sorted({signature(ring) for ring in rings})
        indexed={signature:i for i,signature in enumerate(self.profiles)}
        options={ring:indexed[signature(ring)] for ring in rings}
        self.all_profiles=tuple(range(len(self.profiles)))
        self.belt_profile={name:indexed[signature(tuple(map(tuple,row["fans"])))]
             for name,row in records.items() if tuple(map(tuple,row["fans"])) in options}
        # Score is 36 times (a pentagon's share of covered vertices − residual/6).
        # Every remaining ordinary vertex contributes residual <=6.
        self.score={p:6*shares(ring)[0]-shares(ring)[1] for ring,p in options.items()}

        # Six times a pentagon's share of sum(s_v + p_v - 1) = 42 - n.
        self.loss={p:30-shares(ring)[0]+shares(ring)[1] for ring,p in options.items()}

        @cache
        def menu(trace):
            return tuple(sorted({p for ring,p in options.items()
                        if all(fits(f,t) for f,t in zip(ring,trace))}))
        self.pair_ok=[]
        self.triple_ok=[]
        self.balance=[]
        self.words=[]
        self.inputs=[]
        for ring,word in sorted(words):
            fs=patch(ring,word)
            menus=[menu(t) for _,t in partial_pentagons(fs)]
            root=[self.ids[canonical((a,*fan))] for a,fan in zip(FACE,ring) if 5 not in fan]
            menus.extend([self.all_profiles]*(6-len(menus)))
            labels=z_corner_stars(fs)
            assert [canonical(a for _,a in s) for s in labels]==[canonical((a,*fan)) for a,fan in zip(FACE,ring)]
            # With only two Z, their opposite unit defects make their bases
            # parallel. A supporting plane through a corner of the other
            # contains the entire incident base. They can share just an edge,
            # long-long or short-short, since global boundary orientations are opposite.
            allowed_pair=True
            allowed_triple=True
            for vr,wr in fs[1:]:
                if shape(wr)!='Z':
                    continue
                shared=[v for v in vr if v in (0,1,2,3)]
                if len(shared)==2 and len({FACE[v] for v in shared})==1 and len({wr[vr.index(v)] for v in shared})==1:
                    allowed_triple=False
                allowed_pair &= (len(shared)==2 and len({FACE[v] for v in shared})==1
                                 and all(wr[vr.index(v)]==FACE[v] for v in shared))
            self.pair_ok.append(allowed_pair)
            self.triple_ok.append(allowed_triple)
            self.balance.append(incidence_column(ring,word)[0])
            self.words.append((ring,word))
            self.inputs.append((sorted(menus,key=lambda m:(len(m),m)),root,
                               Counter(shape(w) for _,w in fs),labels))

    @cache
    def ordinary_completions(self,m,s,lo=0):
        if not m:
            return [()] if not s else []
        if not m<=s<=6*m:
            return []
        return [(v,*tail) for v in self.ordinary if v>=lo
                for tail in self.ordinary_completions(m-1,s-self.res[v],v)]

    def profile_groups(self,n):
        groups=defaultdict(set)
        tested=0
        # Five bits per star, with at most thirty pentagon-corner occurrences.
        # Addition is then disjoint-digit addition, so a set of these integers
        # keeps every attainable global histogram without enumerating six-tuples.
        pent=[i for i,m in enumerate(self.multiplicity) if m]
        packed=[sum(1<<(5*pent.index(v)) for v in row) for row in self.profiles]

        @cache
        def completions(value,root):
            counts=Counter(root)
            for v in pent:
                corner=value&31
                value>>=5
                if corner%self.multiplicity[v]:
                    return ()
                if corner:
                    counts[v]=corner//self.multiplicity[v]
            missing=n-counts.total()
            res=12-sum(self.res[v]*c for v,c in counts.items())
            result=[]
            for tail in self.ordinary_completions(missing,res):
                full=counts+Counter(tail)
                key=tuple(sorted(full.items()))
                angles=Counter()
                for v,c in full.items():
                    for a in self.stars[v]:
                        angles[a]+=c
                small,right,obtuse=map(angles.__getitem__,(3,4,6))
                if (small-obtuse)%3 or right%4 or obtuse%2:
                    continue
                result.append((key,(small-obtuse)//3,right//4,obtuse//2))
            return result

        for word_index,(menus,root,inventory,labels) in enumerate(self.inputs):
            if len(menus)!=6 or not all(menus):
                continue
            minima=[0]*7
            loss_minima=[0]*7
            for i in reversed(range(6)):
                minima[i]=minima[i+1]+min(self.score[x] for x in menus[i])
                loss_minima[i]=loss_minima[i+1]+min(self.loss[x] for x in menus[i])
            room=36*(n-len(root)-2)+6*sum(self.res[v] for v in root)
            loss_room=6*(42-n-sum(self.res[v]-1 for v in root))
            if room<minima[0] or loss_room<loss_minima[0]:
                continue
            possible={0:(0,0)}
            for i,menu in enumerate(menus):
                limit=room-minima[i+1]
                loss_limit=loss_room-loss_minima[i+1]
                items=sorted((self.score[x],self.loss[x],packed[x]) for x in menu
                             if self.loss[x]<=loss_limit)
                next_values={}
                for subtotal,(previous_score,previous_loss) in possible.items():
                    for score,loss,delta in items:
                        if previous_score+score>limit:
                            break
                        if previous_loss+loss<=loss_limit:
                            next_values[subtotal+delta]=(previous_score+score,previous_loss+loss)
                possible=next_values
            tested+=len(possible)
            seen=Counter(self.ids[canonical(a for _,a in s)] for s in labels)
            root_key=tuple(sorted(root))
            for value in possible:
                for key,t,r,b in completions(value,root_key):
                    if t<inventory['T'] or r<inventory['R'] or b<inventory['A']+max(2,inventory['Z']):
                        continue
                    full=dict(key)
                    if all(full.get(v,0)>=c for v,c in seen.items()):
                        groups[key].add(word_index)
        return groups,tested

    def compatible_multisets(self,counts,words):
        # The complete typed star is observed from each of its z incident Z.
        # It therefore occurs a multiple of z times in the combined four-corner records.
        ids=sorted({s for i in words for s in self.inputs[i][3]})
        entries=[]
        for s in ids:
            z=sum(k=='Z' for k,_ in s)
            coarse=self.ids[canonical(a for _,a in s)]
            entries.append((coarse,z))
        lookup={s:i for i,s in enumerate(ids)}
        totals=Counter()
        for v,n in counts.items():
            for a in self.stars[v]:
                totals[a]+=n
        b=totals[6]//2
        # Group roots with identical four-star and first-layer inventory requirements.
        by_signature=defaultdict(list)
        for i in words:
            terms=tuple(sorted(lookup[s] for s in self.inputs[i][3]))
            inv=self.inputs[i][2]
            by_signature[terms,inv['A'],inv['Z'],self.balance[i]].append(i)
        supported=set()
        solutions=0
        inventories=defaultdict(set)
        for number_z in range(2,b+1):
            rows=[]
            for (terms,mina,minz,balance),labels in by_signature.items():
                labels=[i for i in labels if (number_z!=2 or self.pair_ok[i])
                         and (number_z!=3 or self.triple_ok[i])]
                if minz<=number_z and mina<=b-number_z and labels:
                    rows.append((terms,labels,balance))
            observed=[0]*len(ids)
            def visit(left,low,selected):
                nonlocal solutions
                used=Counter()
                for j,v in enumerate(observed):
                    coarse,z=entries[j]
                    used[coarse]+=(v+z-1)//z
                if used-counts:
                    return
                if not left:
                    if any(v%z for v,(_,z) in zip(observed,entries)):
                        return
                    # Vertices outside the reached Z stars have only triangles,
                    # rectangles, pentagons and parallelograms. Their remaining
                    # 120-degree corners can only be supplied by A.
                    angles=Counter()
                    for s,v,(_,z) in zip(ids,observed,entries):
                        for k,_ in s:
                            angles[k]+=v//z
                    if angles['A']>4*(b-number_z) or angles['R']>totals[4]:
                        return
                    # Every unordered incidence of two Z faces, marked in
                    # both directions at a common corner or along a common
                    # edge, contributes opposite signed signatures.
                    imbalance=Counter()
                    for j in selected:
                        for k,a in rows[j][2]:
                            imbalance[k]+=a
                    if any(imbalance.values()):
                        return
                    solutions+=1
                    for j in selected:
                        for w in rows[j][1]:
                            supported.add(w)
                            inventories[w].add(((totals[3]-totals[6])//3,totals[4]//4,b-number_z,number_z))
                    return
                for j in range(low,len(rows)):
                    terms=rows[j][0]
                    for q in terms:
                        observed[q]+=1
                    visit(left-1,j,selected+(j,))
                    for q in terms:
                        observed[q]-=1
            visit(number_z,0,())
        return supported,solutions,inventories

    def complement_menus(self,limit):
        # Test whether a specified marked P can leave exactly five other
        # admissible profiles. Addition uses 5-bit fields for the 30 slots.
        pent=[i for i,m in enumerate(self.multiplicity) if m]
        pack=lambda profile:sum(1<<(5*pent.index(v)) for v in profile)
        packed=[pack(profile) for profile in self.profiles]
        cheapest=min(self.score.values())
        reachable={0:0}
        options=sorted((self.score[i],q) for i,q in enumerate(packed))
        for left in (4,3,2,1,0):
            after={}
            for value,used in reachable.items():
                for score,q in options:
                    total=score+used
                    if total+left*cheapest>limit:
                        break
                    after[value+q]=total
            reachable=after
        sums=set(reachable)
        @cache
        def classify(counts):
            histogram=dict(counts)
            total=sum(histogram.get(v,0)*self.multiplicity[v]<<(5*i) for i,v in enumerate(pent))
            # No base-32 overflow is possible in sum of five profiles plus one.
            supported={i for i,p in enumerate(packed) if total-p in sums
                       and all(histogram.get(v,0)>=m for v,m in Counter(self.profiles[i]).items())}
            return frozenset(k for k,i in self.belt_profile.items() if i in supported)
        return classify

    def run(self,n):
        groups,tested=self.profile_groups(n)
        words=set()
        inventory=defaultdict(set)
        inventories_by_global=defaultdict(list)
        profiles=0
        solutions=0
        for counts,menus in groups.items():
            local,count,inv=self.compatible_multisets(Counter(dict(counts)),menus)
            if local:
                profiles+=1
                solutions+=count
                words.update(local)
                viable_totals=set().union(*inv.values())
                for totals in viable_totals:
                    inventories_by_global[totals].append(counts)
                for i,vals in inv.items():
                    inventory[i].update(vals)
        ordered_menus=[]
        if inventories_by_global:
            high=max(sum(c*(36-6*self.res[v]) for v,c in row if self.multiplicity[v])
                     for ls in inventories_by_global.values() for row in ls)
            classify=self.complement_menus(high-min(self.score.values()))
            for totals,lists in sorted(inventories_by_global.items()):
                pbelts=set().union(*(classify(row) for row in lists))
                ceilings={}
                for row in lists:
                    for v,c in row:
                        ceilings[v]=max(ceilings.get(v,0),c)
                ordered_menus.append(dict(TRAZ=totals,pentagon_belts=sorted(pbelts),
                            vertex_star_maxima=[[self.stars[v],ceilings[v]] for v in sorted(ceilings)]))
        return dict(vertices=n,root_histograms_examined=tested,global_star_lists=len(groups),
                    earlier_words=len(set().union(*groups.values())) if groups else 0,
                    surviving_star_lists=profiles,compatible_z_inventory_choices=solutions,
                    inventory_domains=ordered_menus,
                    possible_root_words=[self.words[i] for i in sorted(words)],
                    root_face_inventories=[dict(ring=self.words[i][0],word=self.words[i][1],TRAZ=sorted(inventory[i]))
                                           for i in sorted(words)])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('vertices',nargs='+',type=int)
    parser.add_argument('--output')
    parser.add_argument('--exclude-q932', action='store_true',
                        help='use the independent global pentagon/trapezoid cross-exclusion')
    args=parser.parse_args()
    tests=Inventory(args.exclude_q932)
    records=[]
    for n in args.vertices:
        record=tests.run(n)
        record["excluded_q932"]=args.exclude_q932
        records.append(record)
        print(n,record['global_star_lists'],record['surviving_star_lists'],len(record['possible_root_words']),flush=True)
    if args.output:
        with open(args.output,'w') as f:
            json.dump(records,f,indent=2)
            f.write('\n')
