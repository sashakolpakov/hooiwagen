"""Price a native shell with cyclic score histograms on light subblocks.

Cyclic first differences are stored in the fixed order 0,1,...,p-1. A cap
limits their support. An overfull residue is tested *before* applying that
cap. Its output is a nonzero homogeneous threshold witness, which can lie on
a different shell. Incomplete histograms can leave the requested shell unknown.
"""
from collections import Counter
from dataclasses import dataclass
from functools import cache
from math import isqrt


@dataclass
class Histogram:
    mass: int
    jumps: dict              # C(r)-C(r-1) on the circle
    runs: tuple              # positive [start,end) intervals and their counts


def integrate(second, mass, p):
    """Yield (start,end,C(start),slope) from cyclic second differences and mass.

    First integrate with slope at -1 initially zero. Subtract its mean to
    obtain a periodic first difference of mean zero. The second integration
    fixes the count at -1 using the supplied total mass.
    """
    second = {r:z for r,z in second.items() if z}
    assert sum(second.values()) == 0
    correction, rem = divmod(-sum((p-r)*z for r,z in second.items()),p)
    assert rem == 0
    cuts = sorted({0,p} | second.keys())
    slope, previous, area = correction,0,0
    pieces = []
    for a,b in zip(cuts,cuts[1:]):
        slope += second.get(a,0)
        m = b-a
        pieces.append((a,b,previous+slope,slope))
        area += m*previous + slope*(m*(m+1)//2)
        previous += m*slope
    assert previous == 0
    base, rem = divmod(mass-area,p)
    assert rem == 0
    for a,b,value,slope in pieces:
        first,last = base+value,base+value+(b-a-1)*slope
        assert min(first,last) >= 0
        yield a,b,first,slope


def materialize(pieces, mass, p, cap, max_bin):
    """Return (histogram,overfull residue,jump count). A missed cap is distinct."""
    num = 0
    for a,b,first,slope in pieces:
        last = first+(b-a-1)*slope
        if first>max_bin or last>max_bin:
            return None,(a if first>max_bin else b-1),None
        if slope:
            assert b-a <= max_bin+1
            num += b-a
    if num > cap:
        return None,None,num
    jumps = {r:slope for a,b,_,slope in pieces if slope for r in range(a,b)}
    start,value,runs = 0,pieces[0][2],[]
    for r in sorted(jumps):
        if r:
            if value:
                runs.append((start,r,value))
            start,value = r,value+jumps[r]
    if value:
        runs.append((start,p,value))
    assert sum((b-a)*v for a,b,v in runs) == mass
    return Histogram(mass,jumps,tuple(runs)),None,num


def intersections(left, right, target, p):
    """Every ordered pair of residues meeting the target occurs in one interval."""
    for a,b,lc in left.runs:
        for c,d,rc in right.runs:
            start = (target-d+1)%p
            end = start+d-c
            for lo,hi in ((start,min(end,p)),(0,max(0,end-p))):
                low,high = max(a,lo),min(b,hi)
                if low < high:
                    yield low,high,lc,rc


def join_count(left,right,target,p):
    return sum((hi-lo)*lc*rc for lo,hi,lc,rc in intersections(left,right,target,p))


def select_pair(left,right,target,p,rank):
    for lo,hi,lc,rc in intersections(left,right,target,p):
        count = (hi-lo)*lc*rc
        if rank < count:
            move,within = divmod(rank,lc*rc)
            r_left,r_right = divmod(within,rc)
            r = lo+move
            return r,(target-r)%p,r_left,r_right
        rank -= count
    raise IndexError("rank outside conditioned pair count")


class ShortDifference(Exception):
    def __init__(self,word,details):
        self.word,self.details = word,details
        super().__init__("verified nonzero equal-residue difference")


def bit_reversed(n):
    if n < 1 or n & (n-1):
        raise ValueError("positive power-of-two degree required")
    bits = n.bit_length()-1
    return tuple(int(f'{i:0{bits}b}'[::-1],2) for i in range(n))


class LightTree:
    def __init__(self,weights,p,B,cap,order):
        n = len(weights)
        if p<2 or B<=0 or cap<0 or sorted(order)!=list(range(n)):
            raise ValueError("invalid modulus, positive shell, jump cap or order")
        self.weights,self.p,self.B,self.cap,self.order = tuple(weights),p,B,cap,tuple(order)
        self.n = n
        self.stats = dict(cells=0,capped=0,max_jumps=0,max_second=0,missing_arms=0)
        # Conditioning by exact energy only; no array uses the modulus as its size.
        self.mass = [[1]+[0]*(B//2)]
        for _ in range(n):
            old = self.mass[-1]
            self.mass.append([old[e]+2*sum(old[e-t*t] for t in range(1,isqrt(e)+1))
                              for e in range(B//2+1)])
        self.hist = cache(self._hist)

    def digits(self,a,b,e):
        if a==b:
            return [((),0)] if e==0 else []
        t = isqrt(e)
        if t*t!=e:
            return []
        return [((x,),x*self.weights[self.order[a]]%self.p) for x in sorted({-t,t})]

    def splits(self,a,b,e):
        mid = (a+b)//2
        known,missing = [],False
        for u in range(e+1):
            if not self.mass[mid-a][u] or not self.mass[b-mid][e-u]:
                continue
            left,right = self.hist(a,mid,u),self.hist(mid,b,e-u)
            if left is None or right is None:
                missing = True
            else:
                known.append((u,left,right))
        return known,missing

    def _hist(self,a,b,e):
        assert 2*e<=self.B
        self.stats['cells'] += 1
        p = self.p
        second,mass = Counter(),0
        if b-a<=1:
            known,missing = [],False
            for _,r in self.digits(a,b,e):
                mass += 1
                for offset,z in ((0,1),(1,-2),(2,1)):
                    second[(r+offset)%p] += z
        else:
            known,missing = self.splits(a,b,e)
            for _,left,right in known:
                mass += left.mass*right.mass
                for r,x in left.jumps.items():
                    for s,y in right.jumps.items():
                        second[(r+s)%p] += x*y
        if not missing:
            assert mass == self.mass[b-a][e]
        self.stats['max_second'] = max(self.stats['max_second'],sum(v!=0 for v in second.values()))
        pieces = list(integrate(second,mass,p))
        result,r,njumps = materialize(pieces,mass,p,self.cap,self.n+1)
        if r is not None:
            count = next(val+(r-lo)*s for lo,hi,val,s in pieces if lo<=r<hi)
            would_be_jumps = sum(hi-lo for lo,hi,_,s in pieces if s)
            self.extract(a,b,e,r,known,count,would_be_jumps)
        if missing:
            return None
        if result is None:
            self.stats['capped'] += 1
        else:
            self.stats['max_jumps'] = max(self.stats['max_jumps'],njumps)
        return result

    def word(self,a,b,e,r,rank,known=None):
        if b-a<=1:
            return [w for w,s in self.digits(a,b,e) if s==r][rank]
        mid = (a+b)//2
        if known is None:
            known,missing = self.splits(a,b,e)
            assert not missing
        for u,left,right in known:
            number = join_count(left,right,r,self.p)
            if rank<number:
                rl,rr,il,ir = select_pair(left,right,r,self.p,rank)
                return self.word(a,mid,u,rl,il)+self.word(mid,b,e-u,rr,ir)
            rank -= number
        raise IndexError("rank outside known physical fibers")

    def physical(self,x,a=0):
        w = [0]*self.n
        for i,v in enumerate(x,a):
            w[self.order[i]] = v
        return tuple(w)

    def extract(self,a,b,e,r,known,count,would_be_jumps):
        words = [self.word(a,b,e,r,j,known) for j in range(self.n+2)]
        assert len(set(words))==len(words)
        for w in words:
            assert sum(x*x for x in w)==e
            assert sum(x*self.weights[self.order[i]] for i,x in enumerate(w,a))%self.p==r
        for j,w in enumerate(words):
            for i,v in enumerate(words[:j]):
                delta = self.physical(tuple(x-y for x,y in zip(w,v)),a)
                q = sum(x*x for x in delta)
                if 0<q<=self.B:
                    assert sum(x*y for x,y in zip(delta,self.weights))%self.p==0
                    raise ShortDifference(delta,dict(block=(a,b),grade=e,residue=r,
                                                     bin_count=count,jumps=would_be_jumps,
                                                     distinct=len(words),ranks=(i,j),energy=q))
        # n+2 points in R^n have an affine dependence of both signs. If all
        # pairwise dot products were negative, its two convex combinations
        # would coincide while their mutual dot product would be negative.
        raise AssertionError("strictly obtuse set exceeds n+1")

    def search(self):
        B,n,p = self.B,self.n,self.p
        count,word = 0,None
        try:
            for j in range(n):
                for x in range(-isqrt(B),isqrt(B)+1):
                    for e in range((B-1)//2+1):
                        f = B-e-x*x
                        if f<0 or 2*f>B or not self.mass[j][e] or not self.mass[n-1-j][f]:
                            continue
                        left,right = self.hist(0,j,e),self.hist(j+1,n,f)
                        if left is None or right is None:
                            self.stats['missing_arms'] += 1
                            continue
                        target = (-x*self.weights[self.order[j]])%p
                        ways = join_count(left,right,target,p)
                        count += ways
                        if ways and word is None:
                            rl,rr,il,ir = select_pair(left,right,target,p,0)
                            digit_word = self.word(0,j,e,rl,il)+(x,)+self.word(j+1,n,f,rr,ir)
                            word = self.physical(digit_word)
                            assert sum(z*z for z in word)==B
                            assert sum(z*c for z,c in zip(word,self.weights))%p==0
        except ShortDifference as hit:
            return dict(status='short-difference',word=hit.word,extraction=hit.details,
                        shell_lower_bound=count,exact_count=None,stats=self.stats.copy())
        complete = self.stats['missing_arms']==0
        status = 'found' if word is not None else ('empty' if complete else 'unknown')
        return dict(status=status,word=word,shell_lower_bound=count,
                    exact_count=count if complete else None,stats=self.stats.copy())


def native(n,p,omega,B,cap):
    if pow(omega,n,p)!=p-1:
        raise ValueError("invalid power-of-two native root")
    return LightTree([pow(omega,i,p) for i in range(n)],p,B,cap,bit_reversed(n)).search()


def audit():
    from random import Random
    from native_coarse_interval import brute_words

    rng = Random(71205)
    for _ in range(120):
        p = rng.randrange(2,24)
        f,g = ([rng.randrange(4) for i in range(p)] for j in range(2))
        def delta(row):
            return {i:n-row[i-1] for i,n in enumerate(row) if n!=row[i-1]}
        def from_row(row):
            second = delta([row[i]-row[i-1] for i in range(p)])
            pieces = list(integrate(second,sum(row),p))
            h,r,_ = materialize(pieces,sum(row),p,p,max(row))
            assert r is None and h.jumps==delta(row)
            return h
        left,right = from_row(f),from_row(g)
        raw = [sum(f[r]*g[(s-r)%p] for r in range(p)) for s in range(p)]
        second = Counter()
        for r,v in left.jumps.items():
            for s,w in right.jumps.items():
                second[(r+s)%p] += v*w
        aff = list(integrate(second,sum(f)*sum(g),p))
        actual = [first+(r-a)*slope for a,b,first,slope in aff for r in range(a,b)]
        assert actual==raw and all(join_count(left,right,s,p)==raw[s] for s in range(p))
        t = rng.randrange(p)
        ranked = {select_pair(left,right,t,p,j) for j in range(raw[t])}
        assert ranked=={(r,(t-r)%p,i,j) for r in range(p) for i in range(f[r])
                        for j in range(g[(t-r)%p])}
    # Purely constant circular count with no jumps, and all-zero histogram.
    for height in (0,2):
        h,r,_ = materialize(list(integrate({},13*height,13)),13*height,13,0,2)
        assert r is None and not h.jumps and h.mass==13*height
    # No individual work bound depends on this integer circle's length.
    huge=(1<<140)+27
    constant,r,_ = materialize(list(integrate({},3*huge,huge)),3*huge,huge,0,3)
    assert not constant.jumps and join_count(constant,constant,19,huge)==9*huge
    print("120 direct circular convolution and target-unranking checks;",
          "141-bit constant circle integrated at jump cap 0")

    outcomes = Counter()
    for case in range(90):
        n,p,B = rng.choice((1,2,4)),rng.randrange(2,28),rng.randrange(1,10)
        coeff = [rng.randrange(-p,p+1) for _ in range(n)]
        actual = {w for w in brute_words(n,B,True) if sum(a*c for a,c in zip(w,coeff))%p==0}
        for K in (3,p):
            result = LightTree(coeff,p,B,K,bit_reversed(n)).search()
            status,word = result['status'],result['word']
            outcomes[status] += 1
            assert result['shell_lower_bound']<=len(actual)
            if result['exact_count'] is not None:
                assert result['exact_count']==len(actual)
            if status=='short-difference':
                assert 0<sum(x*x for x in word)<=B and sum(a*c for a,c in zip(word,coeff))%p==0
            elif status=='found':
                assert word in actual
            elif status=='empty':
                assert not actual
            else:
                assert K<p
    print("180 independent signed-shell/cap comparisons:",dict(outcomes))

    for n,p,w,B,K in ((4,17,2,5,16),(8,337,191,6,256),(16,97,19,3,64)):
        counts=[]
        coeff=[pow(w,i,p) for i in range(n)]
        for e in range(1,B+1):
            run=native(n,p,w,e,K)
            actual={v for v in brute_words(n,e,True) if sum(a*c for a,c in zip(v,coeff))%p==0}
            assert run['exact_count']==len(actual) and run['word'] in (actual or {None})
            counts.append(len(actual))
        assert counts[:-1]==[0]*(B-1) and counts[-1]>0
        print("native",n,p,w,"cap",K,"exact counts",counts,
              "peak stored jumps",run['stats']['max_jumps'])

    fail=native(8,337,191,6,1)
    partial=native(8,337,191,6,16)
    assert fail['status']=='unknown' and fail['stats']['missing_arms']>0
    assert partial['status']=='found' and partial['exact_count'] is None
    assert 0<partial['shell_lower_bound']<16
    print("n8 p337: cap 1 UNKNOWN; cap 16 prices",partial['shell_lower_bound'],
          "shell-6 words from resolved arms")

    extracted=native(8,17,3,7,10)
    info=extracted['extraction']
    assert extracted['status']=='short-difference' and extracted['exact_count'] is None
    assert info==dict(block=(1,8),grade=3,residue=0,bin_count=12,jumps=14,
                      distinct=10,ranks=(0,1),energy=6)
    # Here some grade splits may already be capped. Verify that the reported
    # size is a genuine lower bound and check its two selected physical words.
    order=bit_reversed(8)
    weights=[pow(3,i,17) for i in order[1:]]
    true=[v for v in brute_words(7,3,True) if sum(c*x for c,x in zip(weights,v))%17==0]
    differences={tuple(a-b for a,b in zip(u,v)) for u in true for v in true}
    assert info['bin_count']<=len(true)
    assert tuple(extracted['word'][i] for i in order[1:]) in differences
    print("pre-cap overfull native n8 p17:",info,"verified threshold word",extracted['word'])

    n=64
    p=(3**n+1)//2
    large=native(n,p,3,2,256)
    assert large['status']=='empty' and large['exact_count']==0
    print("native n64 modulus bits",p.bit_length(),"energy 2 EMPTY;",
          "max jumps",large['stats']['max_jumps'],"max second-difference keys",large['stats']['max_second'])


if __name__=='__main__':
    audit()
