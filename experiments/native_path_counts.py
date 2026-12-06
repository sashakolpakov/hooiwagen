"""Exact target-conditioned signed path counts with sparse finite differences.

Each direction tabulates on the OTHER direction's affine stride, clipped to
both extrema. Source strides divide query strides on each nonconstant pull.
For degree k a knot can create at most k+1 difference sites per translated
boundary, with two extra boundaries for clipping. Compilation charges the
actual knot cap after adding all incoming options, and propagates a failed
vertex as unknown. All predecessor-complete vertices form an order ideal.
Its first exit on each path is unique. Products of two count profiles on an
exit edge are summed on their CRT progression by degree-2k finite differences.
No loop depends on progression length, except binary search for one unrank.
Counts across known edges are certified lower bounds when a cut is incomplete.
"""
from collections import defaultdict
from dataclasses import dataclass
from math import comb

from native_coarse_path_hulls import Hull, coarse_graph, descriptors, intersect, peel


def ceiling(a, b):
    return -((-a)//b)


def plain(h):
    return Hull(h.lo, h.hi, h.lo, 1 if h.lo < h.hi else 0)


@dataclass
class Profile:
    grid: Hull
    k: int
    knots: dict

    def value(self, y):
        g = self.grid
        if not g.has(y):
            return 0
        j = (y-g.lo)//g.stride if g.stride else 0
        return sum(c*comb(j-i+self.k,self.k) for i,c in self.knots.items() if i<=j)

    def boundaries(self):
        return (self.grid.lo+self.grid.stride*i for i in self.knots)


def pull(dest, src, delta, k):
    """Knots of j -> src(dest[j]+delta), with each domain extended by zero."""
    if dest.stride == 0:
        v = src.value(dest.lo+delta)
        return {0:v} if v else {}
    g, step = src.grid, dest.stride
    if g.stride:
        assert step % g.stride == 0
        if (dest.lo+delta-g.lo) % g.stride:
            return {}
    elif (g.lo-dest.lo-delta) % step:
        return {}
    n = dest.count()
    split = {0, (g.hi-dest.lo-delta)//step+1, ceiling(g.lo-dest.lo-delta,step)}
    split.update(ceiling(y-dest.lo-delta,step) for y in src.boundaries())
    sites = {j for s in split for j in range(max(0,s),min(n,s+k+1))}
    out = {}
    for j in sites:
        c = sum((-1)**l*comb(k+1,l)*src.value(dest.lo+step*(j-l)+delta)
                for l in range(min(k+1,j)+1))
        if c:
            out[j] = c
    return out


def oriented_profiles(edges, prefix, suffix, total, k, cap, forward):
    if not forward:
        edges = [[(b,a,d,w) for a,b,d,w in layer] for layer in reversed(edges)]
        prefix, suffix = suffix[::-1], prefix[::-1]
    start = (0,0) if forward else None
    result = [{start:Profile(Hull(0,0,0,0),k,{0:1})}]
    overflow = []
    for i,layer in enumerate(edges,1):
        incoming = defaultdict(list)
        for a,b,_,w in layer:
            incoming[b].append((a,w))
        out = {}
        for b,options in incoming.items():
            if any(a not in result[-1] for a,_ in options):
                continue
            g = intersect(plain(prefix[i][b]),suffix[i][b].reverse(total))
            assert g is not None
            knots = defaultdict(int)
            for a,w in options:
                for j,c in pull(g,result[-1][a],-w,k).items():
                    knots[j] += c
            knots = {j:c for j,c in knots.items() if c}
            if len(knots)>cap:
                overflow.append((i if forward else len(edges)-i,b,len(knots)))
            else:
                out[b] = Profile(g,k,knots)
        result.append(out)
    return (result if forward else result[::-1]), overflow


@dataclass
class Product:
    left: Profile
    right: Profile
    target: int
    grid: Hull
    stop: list

    @classmethod
    def build(cls,left,right,target):
        g = intersect(left.grid,right.grid.reverse(target))
        if g is None:
            return None
        n = g.count()
        cuts = {0,n}
        if g.stride:
            cuts.update(ceiling(v-g.lo,g.stride) for v in left.boundaries())
            cuts.update((target-v-g.lo)//g.stride+1 for v in right.boundaries())
        return cls(left,right,target,g,sorted(i for i in cuts if 0<=i<=n))

    def at(self,i):
        x = self.grid.lo+self.grid.stride*i
        return self.left.value(x)*self.right.value(self.target-x)

    def count(self,length=None):
        length = self.grid.count() if length is None else length
        assert 0<=length<=self.grid.count()
        total = 0
        for a,b in zip(self.stop,self.stop[1:]):
            size = min(b,length)-a
            if size<=0:
                break
            degree = min(size-1,self.left.k+self.right.k)
            values = [self.at(a+j) for j in range(degree+1)]
            for j in range(degree+1):
                total += values[0]*comb(size,j+1)
                values = [y-x for x,y in zip(values,values[1:])]
        return total

    def select(self,rank):
        lo,hi = 0,self.grid.count()
        while lo+1<hi:
            mid=(lo+hi)//2
            if self.count(mid)>rank:
                hi=mid
            else:
                lo=mid
        return self.grid.lo+self.grid.stride*lo,rank-self.count(lo)


class CountCut:
    """A named raw total. A path uses one edge object per layer."""
    def __init__(self,edges,total,k=1,cap=32):
        if k<0 or cap<1:
            raise ValueError('require nonnegative degree and positive knot cap')
        self.total, self.count, self.unknown, self.joins = total,0,[],[]
        self.complete_forward = self.complete_backward = False
        self.straight = []
        self.max_grid = 0
        self.overflow = ([],[])
        self.edges,_,_ = peel(edges,total)
        if not self.edges:
            return
        P,S = descriptors(self.edges)
        self.F,left_over = oriented_profiles(self.edges,P,S,total,k,cap,True)
        self.G,right_over = oriented_profiles(self.edges,P,S,total,k,cap,False)
        self.overflow = left_over,right_over
        self.max_grid = max(pr.grid.count() for tables in (self.F,self.G)
                            for t in tables for pr in t.values())
        self.complete_forward = None in self.F[-1]
        self.complete_backward = (0,0) in self.G[0]
        self.straight = [i for i,layer in enumerate(self.edges)
                         if all(a in self.F[i] and b in self.G[i+1] for a,b,_,_ in layer)]
        if self.complete_forward:
            self.count = self.F[-1][None].value(total)
            return
        for i,layer in enumerate(self.edges):
            for a,b,d,w in layer:
                if a not in self.F[i] or b in self.F[i+1]:
                    continue
                left = self.F[i][a]
                if b not in self.G[i+1]:
                    sgrid=intersect(plain(S[i+1][b]),P[i+1][b].reverse(total))
                    one=Profile(sgrid,0,{0:1})
                    possible=Product.build(left,one,total-w)
                    if possible is not None and possible.count():
                        self.unknown.append((i,a,b,d,w))
                    continue
                prod = Product.build(left,self.G[i+1][b],total-w)
                count = prod.count() if prod else 0
                if count:
                    self.joins.append((count,i,a,b,d,w,prod))
                    self.count += count

    def unrank(self,rank):
        """Unrank physical paths within the certified counted subset."""
        if not 0<=rank<self.count:
            raise IndexError(rank)
        word=[]
        def trace(i,node,score,r,direction):
            steps=[]
            while (i if direction=='F' else len(self.edges)-i)>0:
                left = direction=='F'
                j = i-1 if left else i
                for a,b,d,w in self.edges[j]:
                    if (b if left else a)!=node:
                        continue
                    nxt = a if left else b
                    t = self.F[j] if left else self.G[j+1]
                    ways=t[nxt].value(score-w)
                    if r<ways:
                        score-=w
                        node=nxt
                        if d is not None:
                            steps.append(d)
                        break
                    r-=ways
                else:
                    raise AssertionError('inconsistent path count')
                i += -1 if left else 1
            assert r==score==0
            return steps[::-1] if direction=='F' else steps

        if self.complete_forward:
            return tuple(trace(len(self.edges),None,self.total,rank,'F'))
        for count,i,a,b,d,w,prod in self.joins:
            if rank>=count:
                rank-=count
                continue
            x,rank=prod.select(rank)
            z=self.total-w-x
            r1,r2=divmod(rank,self.G[i+1][b].value(z))
            word=trace(i,a,x,r1,'F')
            if d is not None:
                word.append(d)
            return tuple(word+trace(i+1,b,z,r2,'G'))
        raise AssertionError('inconsistent separator count')

    def rank_word(self,word):
        """Inverse on deterministic physical-digit DAGs, including the closing edge."""
        node,pos,score=(0,0),0,0
        path=[]
        for layer in self.edges:
            choices=[e for e in layer if e[0]==node and
                     (e[2] is None or pos<len(word) and e[2]==word[pos])]
            if len(choices)!=1:
                raise ValueError('absent word or nondeterministic physical digit')
            a,b,d,w=choices[0]
            path.append((choices[0],score))
            node,pos,score=b,pos+(d is not None),score+w
        if pos!=len(word) or score!=self.total:
            raise ValueError('word misses named total')

        def steps_rank(start,end,forward):
            rank=0
            for i in range(start,end):
                edge,x=path[i]
                a,b,d,w=edge
                for other in self.edges[i]:
                    if other==edge:
                        break
                    u,v,_,s=other
                    if forward and v==b:
                        rank+=self.F[i][u].value(x+w-s)
                    elif not forward and u==a:
                        rank+=self.G[i+1][v].value(self.total-x-s)
            return rank

        if self.complete_forward:
            return steps_rank(0,len(path),True)
        rank=0
        for count,i,a,b,d,w,prod in self.joins:
            edge,x=path[i]
            if edge!=(a,b,d,w):
                rank+=count
                continue
            assert prod.grid.has(x)
            offset=(x-prod.grid.lo)//prod.grid.stride if prod.grid.stride else 0
            nright=self.G[i+1][b].value(self.total-w-x)
            return (rank+prod.count(offset)+steps_rank(0,i,True)*nright+
                    steps_rank(i+1,len(path),False))
        raise ValueError('word falls outside the counted cut')


def native_counts(weights,p,r,B,Q,*,k=1,cap=32,generated_cap=None,live_cap=None):
    """All carries; original coarse caps propagate using the release StateCap exception."""
    edges = coarse_graph(weights,p,r,B,Q,generated_cap=generated_cap,live_cap=live_cap)
    if not edges:
        return []
    hull=descriptors(edges)[0][-1][None]
    stride=p*Q
    return [CountCut(edges,t,k,cap) for t in range(hull.lo+(-hull.lo)%stride,hull.hi+1,stride)]


def tests():
    from random import Random
    from native_coarse_interval import brute_words

    # Direct point-by-point tests count independent stride pullbacks, including
    # signed polynomial values, boundaries outside the grid, and AP phases.
    small=Random(540)
    for _ in range(100):
        k=small.randrange(5)
        step=small.randrange(1,6)
        lo=small.randrange(-10,11)
        size=small.randrange(2,24)
        g=Hull(lo,lo+step*(size-1),lo,step)
        src=Profile(g,k,{j:small.randrange(-3,4) for j in range(size) if small.randrange(4)==0})
        newlo,inc,delta=small.randrange(-20,15),step*small.randrange(1,5),small.randrange(-15,16)
        newsize=small.randrange(2,25)
        dest=Hull(newlo,newlo+inc*(newsize-1),newlo,inc)
        got=Profile(dest,k,pull(dest,src,delta,k))
        assert all(got.value(y)==src.value(y+delta) for y in range(dest.lo,dest.hi+1,dest.stride))
        rhs=Profile(dest,small.randrange(4),{j:small.randrange(-3,4) for j in range(newsize)
                                            if small.randrange(3)==0})
        target=small.randrange(-10,60)
        prod=Product.build(src,rhs,target)
        assert (prod.count() if prod else 0)==sum(src.value(x)*rhs.value(target-x)
                                                   for x in range(g.lo,g.hi+1,g.stride))
    N=10**50
    g=Hull(0,N,0,1)
    prod=Product.build(Profile(g,3,{0:1}),Profile(g,2,{0:1}),N)
    assert prod.count()==comb(N+6,6)
    print('100 direct signed-AP pull and CRT product checks; 10^50-grid Vandermonde sum')

    rng=Random(66110)
    partial=0
    for _ in range(180):
        n,p,B,Q=rng.randint(1,6),rng.randint(3,80),rng.randint(0,7),1<<rng.randrange(5)
        weights=[rng.randint(-p,p) for _ in range(n)]
        target=rng.randrange(p)
        hits={x for x in brute_words(n,B,True)
              if (sum(c*d for c,d in zip(weights,x))-target)%p==0}
        for cap in (2,1000):
            cuts=native_counts(weights,p,target,B,Q,k=rng.randint(0,3),cap=cap)
            found=set()
            for c in cuts:
                for j in range(c.count):
                    word=c.unrank(j)
                    assert word in hits and word not in found and c.rank_word(word)==j
                    found.add(word)
            if any(c.unknown for c in cuts):
                assert cap==2
                partial+=1
            else:
                assert found==hits
    print('180 independent exhaustive shell comparisons at two caps;',
          partial,'runs produced certified partial counts')

    n,p,omega=8,337,191
    weights=[(pow(omega,i,p)+p//2)%p-p//2 for i in reversed(range(n))]
    for B in range(1,7):
        cuts=native_counts(weights,p,0,B,4,k=0,cap=24)
        assert not any(c.unknown for c in cuts)
        words={c.unrank(j) for c in cuts for j in range(c.count)}
        actual={x for x in brute_words(n,B,True) if sum(a*xj for a,xj in zip(weights,x))%p==0}
        assert words==actual and len(words)==(16 if B==6 else 0)
        if B==6:
            c,=cuts
            assert not c.complete_forward and not c.complete_backward and not c.straight
            assert all(c.rank_word(c.unrank(j))==j for j in range(c.count))
            layers=sorted({j[1] for j in c.joins})
            assert layers==[3,4,5,6,7]
            print('n8 p337 reverse: 16 minimum words; first-exit cut uses',len(c.joins),
                  'positive edges at layers',layers,'and no single layer suffices')

    # This counts the whole attainable threshold. Any |a_i|<=2 gives |f(3)|<2p.
    # Divisibility then requires f(3)=0 or +/-p. The zero case forces a_i=0
    # successively mod 3. Balanced ternary of p is 1 then n copies of -1;
    # local balanced carrying never increases the digit l1 norm. Thus even
    # +/-p needs l1>=65. With energy<=10, a remaining coefficient of magnitude
    # 3 allows at most one unit; ord_p(3)=128 gives precisely signed rotations.
    n=64
    p=(3**n+1)//2
    order=list(range(1,63))+[0,63]
    weights=[(pow(3,i,p)+p//2)%p-p//2 for i in order]
    expected=set()
    for j in range(n):
        f=[0]*n
        f[j]=3
        f[(j+1)%n]=1 if j+1==n else -1
        expected.update(tuple(sign*f[i] for i in order) for sign in (-1,1))
    for B in range(1,11):
        cuts=native_counts(weights,p,0,B,1,k=0,cap=16)
        assert not any(c.unknown for c in cuts)
        assert sum(c.count for c in cuts)==(128 if B==10 else 0)
        if B==10:
            c,=cuts
            assert {c.unrank(j) for j in range(c.count)}==expected
            profiles=[pr for tables in (c.F,c.G) for layer in tables for pr in layer.values()]
            length,knots=max((pr.grid.count(),len(pr.knots)) for pr in profiles)
            assert length>10**30 and knots<=16
            print('n64, base 3: all 128 signed rotations, lower shells empty;',
                  length,'grid positions in a completed',knots,'-knot profile')

    # Dense, rather than sparse, on a huge allowed score interval. All labels
    # of a 120-bit integer can be chosen on the left and rebuilt on the right.
    m=120
    weights=[1<<j for j in range(m)]+[-(1<<j) for j in reversed(range(m))]
    edges=[]
    for i,w in enumerate(weights):
        a=(0,0) if i==0 else 0
        b=None if i+1==len(weights) else 0
        edges.append([(a,b,0,0),(a,b,1,w)])
    c=CountCut(edges,0,k=0,cap=1)
    assert not c.unknown and c.count==c.max_grid==1<<m
    mid=c.F[m][0]
    assert mid.grid.count()==1<<m and mid.knots=={0:1}
    for j in (0,1,19,(1<<99)+17,(1<<120)-1):
        word=c.unrank(j)
        assert word[:m]==word[m:][::-1] and c.rank_word(word)==j
    print('120-bit equality DAG: all 2^120 attained joint labels counted;',
          'the middle interval uses one constant knot')


if __name__=='__main__':
    tests()
