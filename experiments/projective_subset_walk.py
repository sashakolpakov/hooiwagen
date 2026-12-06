"""Exact amplitudes for a two-child coherent subset walk on native, projective reading records.

The physical marker solves only shared original-lattice lines at the supplied
cap. The classical audit scans both lists to compress the walk by permutation
symmetry. Those class counts are not advice to the marking or starting circuit.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

from flint import fmpq_mat, fmpz_mat

from blind_second_frame import nonminimum_anchor, select
from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball
from primitive_frame_pair import integral, multiplication, rotate
from projective_parity_join import add, allowance, direction, gauss_gcd, gaussian_ball, mul, price_line, scale


def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def unrank_subset(n,k,rank):
    """Colexicographic subset, via k binary searches on the raw index range."""
    assert 0<=rank<choose(n,k)
    result=[]
    upper=n
    for size in range(k,0,-1):
        lo,hi=size-1,upper
        while hi-lo>1:
            mid=(lo+hi)//2
            if choose(mid,size)<=rank:
                lo=mid
            else:
                hi=mid
        rank-=choose(lo,size)
        result.append(lo)
        upper=lo
    assert rank==0
    return tuple(reversed(result))


def rank_subset(subset):
    return sum(choose(item,size) for size,item in enumerate(subset,1))


class Children:
    def __init__(self,p):
        self.p=p
        self.omega={41:3,257:4}[p]
        V=fmpz_mat(native_basis(4,p,self.omega)).transpose()
        anchor,self.cap=nonminimum_anchor(V)
        self.acquisition=Counter()
        self.height,choices=select(V,anchor,self.omega,p,self.acquisition)
        _,self.a,self.b,self.c,_,_=next(entry for entry in choices if entry[0]==1)
        second=integral(self.c*fmpq_mat(multiplication([self.a,self.b,0,0])).inv()*fmpq_mat(V))
        self.y=gaussian_ball(self.cap)
        self.z=gaussian_ball(allowance(V,second,self.cap))
        self.N=len(self.y)*len(self.z)-1
        self.skip=self.y.index((0,0))*len(self.z)+self.z.index((0,0))
        self.pi=gauss_gcd((p,0),(-pow(self.omega,2,p),1))

    def lookup(self,side,index):
        assert 0<=index<self.N
        y,z=divmod(index+int(index>=self.skip),len(self.z))
        y,z=self.y[y],self.z[z]
        if side==0:
            key=add(scale(self.c,y),scale(-self.a,z)),scale(self.b,z)
        else:
            key=scale(self.b,mul((0,1),z)),add(scale(self.c,y),scale(-self.a,z))
        return direction(key)

    def price(self,key):
        return price_line(key,self.a,self.b,self.c,self.p,self.omega,self.cap,self.pi)

    def marker(self,left,right):
        # All matches inside these two subsets. At most k distinct line solves.
        labels={self.lookup(0,i) for i in left} & {self.lookup(1,i) for i in right}
        affordable=[]
        for key in sorted(labels):
            least,words,_=self.price(key)
            if words:
                witness=min(words,key=lambda w:(energy(w),w))
                assert energy(witness)==least
                affordable.append((least,canonical_word(witness)))
        return min(affordable,default=None)


def canonical_word(word):
    return min(signed_rotations(word))


def signed_rotations(word):
    v=tuple(word)
    orbit=[]
    for _ in range(2*len(word)):
        orbit.append(v)
        v=rotate(v)
    return orbit


def audit_colors(children,k):
    labels=[[children.lookup(side,i) for i in range(children.N)] for side in (0,1)]
    counts=[Counter(row) for row in labels]
    shared=sorted(counts[0].keys() & counts[1].keys())
    good=[]; bad=[]; roots=set()
    for label in shared:
        _,words,_=children.price(label)
        (good if words else bad).append(label)
        roots.update(canonical_word(w) for w in words)
        assert all(evaluate(w,children.omega,children.p)==0 for w in words)
    assert len(roots)==1
    canonical=next(iter(roots))
    # Exercise the genuine bounded-subset marker at every type of shared
    # key. This is an audit after the input-dependent oracle has been fixed.
    example_prices=0
    for key in shared:
        subsets=[]
        for row in labels:
            first=row.index(key)
            fillers=(i for i in range(k+1) if i!=first)
            subsets.append(tuple(sorted([first]+[next(fillers) for _ in range(k-1)])))
        common={labels[0][i] for i in subsets[0]} & {labels[1][j] for j in subsets[1]}
        example_prices+=len(common)
        marked=bool(common.intersection(good))
        witness=children.marker(*subsets)
        assert (witness==(energy(canonical),canonical)) if marked else (witness is None)
    print("marker control lookups",2*k*len(shared),"line prices",example_prices)
    populations=lambda col: tuple(tuple(side[l] for l in col) for side in counts)
    return populations(good),populations(bad),len(shared),canonical


def combinations_by_size(population,k):
    """All type counts in a uniform subset, last bucket implicit."""
    if len(population)==1:
        if k<=population[0]:
            yield (k,)
        return
    for v in range(min(k,population[0])+1):
        for rest in combinations_by_size(population[1:],k-v):
            yield (v,)+rest


def intersection_probability(NL,NR,kL,kR,weights):
    # Include/exclude the events that both samples contain a given label.
    # Within each side, include/exclude the labels absent from its subset.
    left,right=weights
    keys=range(len(left))
    def all_appear(n,k,pop,selected):
        return sum((-1)**size*sum(choose(n-sum(pop[j] for j in drop),k)
                                  for drop in combinations(selected,size))
                   for size in range(len(selected)+1))
    total=0
    for size in range(1,len(left)+1):
        for selected in combinations(keys,size):
            total+=(-1)**(size+1)*all_appear(NL,kL,left,selected)*all_appear(NR,kR,right,selected)
    return Fraction(total,choose(NL,kL)*choose(NR,kR))


def pair_grover(single,steps):
    # Uniform independent pair, phase reversal on a priced affordable key,
    # followed by reflection about its original uniform state.
    good=bad=Fraction(1)
    for _ in range(steps):
        avg=(1-single)*bad-single*good
        good,bad=2*avg+good,2*avg-bad
    assert single*good**2+(1-single)*bad**2==1
    return single*good**2


def cached_left_distribution(N,k,good,bad):
    """Census for the independent audit. The circuit never computes a or g."""
    left=good[0]+bad[0]
    right=good[1]+bad[1]
    counts=Counter()
    for mask in range(1<<len(left)):
        present=[i for i in range(len(left)) if mask>>i&1]
        possible=N-sum(left)+sum(left[i] for i in present)
        amount=sum((-1)**missing*choose(possible-sum(left[i] for i in subset),k)
                   for missing in range(len(present)+1)
                   for subset in combinations(present,missing))
        a=sum(right[i] for i in present)
        g=sum(right[i] for i in present if i<len(good[0]))
        assert amount>=0
        counts[a,g]+=amount
    assert sum(counts.values())==choose(N,k)
    return counts


def cached_left_mass(N,distribution,steps):
    """Price at most one line after amplifying all inexpensive key matches."""
    ground=false=Fraction(0)
    normalization=sum(distribution.values())
    common_mass={a:pair_grover(Fraction(a,N),steps) for a,g in distribution if a}
    for (a,g),count in distribution.items():
        if a:
            weight=common_mass[a]*count/normalization
            ground+=weight*Fraction(g,a)
            false+=weight*Fraction(a-g,a)
    return ground,false,1-ground-false


class LumpedJohnson:
    """One amplitude per directed edge type, measured per microscopic edge."""
    def __init__(self,N,k,good):
        self.N=N; self.k=k; self.degree=2*k*(N-k)
        masses=tuple(tuple(side)+(N-sum(side),) for side in good)
        self.masses=masses
        sides=[list(combinations_by_size(m,k)) for m in masses]
        self.vertices=list(product(*sides))
        self.items=[]
        lookup={}
        self.outgoing=[]
        self.vertex_size=[]
        self.mark=[]
        for u,(left,right) in enumerate(self.vertices):
            comp=(left,right)
            self.vertex_size.append(prod(choose(m,qty) for ms,cs in zip(masses,comp)
                                         for m,qty in zip(ms,cs)))
            self.mark.append(any(a and b for a,b in zip(left[:-1],right[:-1])))
            edges=[]
            for side in (0,1):
                cs,ms=comp[side],masses[side]
                for i,old in enumerate(cs):
                    for j,(occupied,total) in enumerate(zip(cs,ms)):
                        count=old*(total-occupied)
                        if count:
                            index=len(self.items)
                            lookup[comp,side,i,j]=index
                            self.items.append((u,side,i,j,count))
                            edges.append(index)
            assert sum(self.items[e][-1] for e in edges)==self.degree
            self.outgoing.append(edges)
        self.back=[]
        for u,side,i,j,count in self.items:
            dest=[list(row) for row in self.vertices[u]]
            dest[side][i]-=1; dest[side][j]+=1
            opposite=lookup[tuple(tuple(row) for row in dest),side,j,i]
            self.back.append(opposite)
            v=self.items[opposite][0]
            assert count*self.vertex_size[u]==self.items[opposite][-1]*self.vertex_size[v]
        assert all(self.back[self.back[e]]==e for e in range(len(self.back)))
        self.edges=choose(N,k)**2*self.degree
        self.amp=[1]*len(self.items)
        self.den=1

    def step(self):
        # C reflects about the uniform neighbor vector at an unmarked tail,
        # and acts as -I at a marked tail. S reverses the directed edge.
        out=[0]*len(self.amp)
        for u,edges in enumerate(self.outgoing):
            mean_num=0 if self.mark[u] else sum(self.items[e][-1]*self.amp[e] for e in edges)
            for e in edges:
                out[self.back[e]]=2*mean_num-self.degree*self.amp[e]
        self.amp=out
        self.den*=self.degree

    def probabilities(self,bad):
        common=0; all_weight=0; false_only=Fraction(0)
        conditional={}
        for u,edges in enumerate(self.outgoing):
            weight=self.vertex_size[u]*sum(self.items[e][-1]*self.amp[e]**2 for e in edges)
            all_weight+=weight
            if self.mark[u]:
                common+=weight
            elif bad[0]:
                l,r=(side[-1] for side in self.vertices[u])
                if (l,r) not in conditional:
                    conditional[l,r]=intersection_probability(self.masses[0][-1],self.masses[1][-1],
                                                               l,r,bad)
                false_only+=conditional[l,r]*weight
        normalizer=self.edges*self.den**2
        assert all_weight==normalizer
        return Fraction(common,normalizer), false_only/normalizer


def direct_check():
    # Literal directed microstates validate the compressed dynamics, including
    # a within-category swap (same type, different vertices).
    N,k=4,2
    left_colors=(0,0,1,2); right_colors=(0,1,1,2)
    model=LumpedJohnson(N,k,((2,1),(1,2)))
    subsets=list(combinations(range(N),k))
    assert all(unrank_subset(N,k,rank_subset(v))==v for v in subsets)
    vertices=list(product(subsets,subsets))
    neighbors={}
    for v in vertices:
        cand=[]
        for t in vertices:
            same=[v[i]==t[i] for i in (0,1)]
            if sum(same)==1:
                side=same.index(False)
                if len(set(v[side])&set(t[side]))==k-1:
                    cand.append(t)
        neighbors[v]=cand
    def marked(v):
        l={left_colors[i] for i in v[0]}
        r={right_colors[i] for i in v[1]}
        return bool(l&r&{0,1})
    amps={(v,w):1 for v,ns in neighbors.items() for w in ns}
    den=1
    for step in range(7):
        expected=Fraction(sum(q*q for (v,w),q in amps.items() if marked(v)),len(amps)*den**2)
        assert model.probabilities(((),()))[0]==expected
        if step==6: break
        out={}
        for v,ns in neighbors.items():
            total=0 if marked(v) else sum(amps[v,w] for w in ns)
            for w in ns:
                out[w,v]=2*total-model.degree*amps[v,w]
        den*=model.degree
        amps=out
        model.step()
    small=cached_left_distribution(N,k,((2,1),(1,2)),((1,),(1,)))
    vectors={s:[Fraction(1)]*N for s in subsets}
    for step in range(7):
        totals=[Fraction(0)]*3
        for s,vec in vectors.items():
            found={left_colors[i] for i in s}
            for j,amp in enumerate(vec):
                tag=right_colors[j]
                typ=(0 if tag in (0,1) else 1) if tag in found else 2
                totals[typ]+=amp**2/(N*len(subsets))
            phased=[-amp if right_colors[j] in found else amp for j,amp in enumerate(vec)]
            vectors[s]=[2*sum(phased)/N-amp for amp in phased]
        assert tuple(totals)==cached_left_mass(N,small,step)
    return len(amps)


def show(p):
    return f"{float(p):.9f}"


def run(p,k):
    children=Children(p)
    N=children.N
    for rank in (0,1,choose(N,k)//3,choose(N,k)//2,choose(N,k)-1):
        assert rank_subset(unrank_subset(N,k,rank))==rank
    good,bad,common,rep=audit_colors(children,k)
    print("native",p,children.omega,"cap",children.cap,"child records per side",N,
          "component table sizes",len(children.y),len(children.z),"index lookup skips zero")
    print("blind supplier counts",dict(children.acquisition),"frame",(children.a,children.b,children.c))
    print("audit-only raw lookups",2*N,"distinct lines priced",common,"good masses",good,
          "other common masses",bad,"one physical signed orbit representative",rep)
    single=intersection_probability(N,N,1,1,good)
    print("single independent pair mass",str(single),"k independent pairs",show(1-(1-single)**k))
    model=LumpedJohnson(N,k,good)
    zero,undesired=model.probabilities(bad)
    assert zero==intersection_probability(N,N,k,k,good)
    combined=tuple(a+b for a,b in zip(good,bad))
    assert zero+undesired==intersection_probability(N,N,k,k,combined)
    cache_dist=cached_left_distribution(N,k,good,bad)
    cache_zero=cached_left_mass(N,cache_dist,0)
    assert cache_zero[0]==intersection_probability(N,N,k,1,good)
    assert sum(cache_zero[:2])==intersection_probability(N,N,k,1,combined)
    print("uniform subset size",k,"raw matched ground probability",show(zero),
          "shared false-only",show(undesired),"no shared key",show(1-zero-undesired),
          "rational numerator/denominator",str(zero))
    print("microvertices",choose(N,k)**2,"directed degree",model.degree,
          "simulation vertex/edge types",len(model.vertices),len(model.items))
    # Fixed schedule set before either oracle inspection. Exact arithmetic is
    # retained internally; decimal output is rounded only for display.
    for step in range(1,4*k+1):
        model.step()
        t,f=model.probabilities(bad)
        if step in (k,2*k,4*k):
            # Charge both deletion and insertion in the reversible cache.
            # Ordinary pair Grover costs four record queries + two prices per
            # phase flip, then two record queries + one price to emit a witness.
            record_budget=2*k+2*step
            price_budget=k+2*step
            grover_budget=min((record_budget-2)//4,(price_budget-1)//2)
            best=max(pair_grover(single,j) for j in range(grover_budget+1))
            print("steps",step,"ground",show(t),"false-only",show(f),"no common",show(1-t-f),
                  "worst-case record/price calls",record_budget,price_budget,
                  "independent pairs at same record budget",show(1-(1-single)**(record_budget//2)),
                  "pair Grover at same number of iterations",show(pair_grover(single,step)),
                  "best pair Grover within both primitive budgets",grover_budget,show(best))
            cached=cached_left_mass(N,cache_dist,step)
            calls=k+2*step+1
            # Give a classical random-subset join free identification of an
            # affordable line among *all* observed cross-matches, and allow
            # its best deterministic split of this many distinct raw records.
            best_join,split=max((intersection_probability(N,N,j,calls-j,good),j)
                                for j in range(1,calls))
            print("cached left, right-only steps",step,
                  "ground/false-only/no match",*(show(v) for v in cached),
                  "record calls",calls,"at most one native line price",
                  "best uniform two-list sampling with free prices",show(best_join),"split",split,calls-split)
    T=2*k
    randomized=(cache_zero[0]+sum(cached_left_mass(N,cache_dist,t)[0] for t in range(T))/T)/2
    print("cached left blind half-zero/half-uniform step schedule, T",T,
          "ground",show(randomized),"worst-case child calls",k+2*(T-1)+1,"one line price")
    print("small literal directed-edge check",direct_check(),"edges, six unitary steps")
    # Native sphere is used only here. A clean physical state is possible
    # even if the heralded subset/edge registers are entangled: every herald
    # returns the same canonical word, and the rotation register can be
    # erased by inverse ranking from the generated physical word.
    n=len(rep)
    orbit=signed_rotations(rep)
    inverse={word:i for i,word in enumerate(orbit)}
    assert len(inverse)==2*n and all(inverse[w]==i for i,w in enumerate(orbit))
    ambient,nodes=ball([[int(i==j) for i in range(n)] for j in range(n)],(0,)*n,Fraction(children.cap))
    original={v for v in ambient if any(v) and evaluate(v,children.omega,p)==0}
    assert set(orbit)==original and all(energy(v)==children.cap for v in original)
    print("independent cap-sphere nodes",nodes,"true physical ground orbit",len(orbit))


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--prime",type=int,choices=(41,257),default=41)
    parser.add_argument("--subset",type=int,choices=(2,4,8),default=4)
    args=parser.parse_args()
    run(args.prime,args.subset)
