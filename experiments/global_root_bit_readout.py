"""Decode a singleton root key using the whole, unconditioned binary sum histogram.

Every bit use queries the same root progression counter. No omitted-bit histogram
is built. Root targets come from an input interval by rank, not from an assignment.
"""

from bisect import bisect_left, bisect_right
from collections import Counter
from functools import cache
from itertools import accumulate, product
from random import Random
from time import perf_counter

from mixed_jump_pivot import diff, prony, translate


def floor_sum(count, modulus, slope, offset):
    """Sum floor((slope*i+offset)/modulus) for 0<=i<count, signed input."""
    total = 0
    while True:
        q, slope = divmod(slope, modulus)
        total += q*count*(count-1)//2
        q, offset = divmod(offset, modulus)
        total += q*count
        top = slope*count+offset
        if top < modulus:
            return total
        count, offset = divmod(top,modulus)
        slope,modulus = modulus,slope


def count_below(count, modulus, slope, offset, upper):
    """Number of residues [slope*i+offset]_mod below upper."""
    if upper <= 0:
        return 0
    if upper >= modulus:
        return count
    return (floor_sum(count, modulus, slope, offset+modulus)
            - floor_sum(count, modulus, slope, offset+modulus-upper))


class RootRuns:
    """Run intervals are in the cyclic order of a single root jump direction."""
    def __init__(self, p, direction, mass, jumps):
        assert direction % p and sum(jumps.values()) == 0
        self.p = p
        self.inv = pow(direction,-1,p)
        delta = {(k*self.inv)%p:v for k,v in jumps.items()}
        val0, rem = divmod(mass+sum(v*((p-1)//2-(-x)%p) for x,v in delta.items()),p)
        assert rem == 0
        self.runs = []
        boundaries = sorted({0,p,*delta})
        current = val0
        for lo,hi in zip(boundaries,boundaries[1:]):
            if lo:
                current += delta[lo]
            assert current >= 0
            if current:
                self.runs.append((lo,hi,current))
        assert sum((hi-lo)*weight for lo,hi,weight in self.runs)==mass
        self.ap_queries = 0

    def ap(self, first, step, length):
        if length < 0:
            raise ValueError("negative progression length")
        self.ap_queries += 1
        start = first*self.inv % self.p
        stride = step*self.inv % self.p
        return sum(weight*(count_below(length,self.p,stride,start,hi)
                           - count_below(length,self.p,stride,start,lo))
                   for lo,hi,weight in self.runs)

    def point(self, key):
        return self.ap(key,0,1)

    def interval(self, low, high):
        if not (0 <= low <= high < self.p):
            raise ValueError("expected an ordinary inclusive residue interval")
        return self.ap(low,1,high-low+1)

    def key_at_rank(self, low, high, rank):
        if not (0 <= rank < self.interval(low,high)):
            raise IndexError("empty interval or rank out of range")
        while low < high:
            mid = (low+high)//2
            left = self.interval(low,mid)
            if rank < left:
                high = mid
            else:
                low,rank = mid+1,rank-left
        return low,rank


class SparseRoot(RootRuns):
    """A sparse complete root histogram also answers AP sums without p entries."""
    def __init__(self, p, records):
        self.p = p
        self.records = dict(records)
        self.ap_queries = 0

    @cache
    def inverse_step(self, step):
        return pow(step,-1,self.p)

    def ap(self, first, step, length):
        if not 0 <= length <= self.p:
            raise ValueError("expected a single progression traversal")
        self.ap_queries += 1
        if not step % self.p:
            return length*self.records.get(first%self.p,0)
        inv = self.inverse_step(step)
        return sum(weight for x,weight in self.records.items()
                   if (x-first)*inv % self.p < length)


def bit_marginals(root, key, increments):
    count = root.point(key)
    marked = []
    p = root.p
    for a in increments:
        if a % p == 0:
            weight,remainder = divmod(count,2)
        else:
            even = root.ap(key-a, -2*a, (p+1)//2)
            odd = root.ap(key-2*a, -2*a, (p-1)//2)
            weight,remainder = divmod(even-odd,2)
        if remainder or not 0 <= weight <= count:
            raise ValueError("root model is inconsistent with the binary factors")
        marked.append(weight)
    return count,tuple(marked)


def bits_at_singleton(root,key,increments,offset):
    count, marks = bit_marginals(root,key,increments)
    if count != 1:
        raise ValueError("unique transcript required")
    assert (offset+sum(a*b for a,b in zip(increments,marks)))%root.p==key
    return marks


def cube_moments(offset, increments, order, p):
    seq = [pow(offset,j,p) for j in range(order+1)]
    for a in increments:
        moved = translate(seq,a,p)
        seq = [(u+v)%p for u,v in zip(seq,moved)]
    return seq


def binary_root_catalog(offset, increments, p):
    # An unconditional whole-root constructor for the small graph. Its
    # output never includes assignments, physical prefixes or bit counts.
    current = Counter({offset%p:1})
    for a in increments:
        moved = Counter({(x+a)%p:v for x,v in current.items()})
        current += moved
    return SparseRoot(p,current)


def large_replay():
    p = 2**61-1
    h = 536870909
    width = 2**48
    start = 2233445566778899
    # Two further generators make four disjoint intervals in h-order.
    extras = (3*width+137,11*width+19)
    increments = [h*(1<<j)%p for j in range(48)] + [h*t%p for t in extras]
    cap = 8
    moments = cube_moments(start,increments,2*cap+1,p)
    learned = prony(diff(moments,h,p),p,cap)
    root = RootRuns(p,h,1<<len(increments),learned)
    # Independent sparse identity of the complete generator product.
    expected = Counter()
    for b0,b1 in product((0,1),repeat=2):
        initial = (start+h*(b0*extras[0]+b1*extras[1]))%p
        expected[initial] += 1
        expected[(initial+h*width)%p] -= 1
    assert learned == dict(expected) and len(learned)==8

    lo = p//4
    for width_bits in range(20,62):
        hi=min(p-1,lo+(1<<width_bits))
        amount=root.interval(lo,hi)
        if amount:
            break
    assert amount>0
    key, within = root.key_at_rank(lo,hi,0)
    assert all(wt==1 for _,_,wt in root.runs)
    for rank in (amount//2,amount-1):
        later,ind = root.key_at_rank(lo,hi,rank)
        assert ind==0 and root.interval(lo,later)==rank+1
    # Independent small wrap enumeration audits only the already selected
    # root interval. The decoder above never uses this cost or these offsets.
    direct=wraps=0
    for a,b in product((0,1),repeat=2):
        initial=start+h*(a*extras[0]+b*extras[1])
        for w in range(-((hi-initial)//p),(initial+h*(width-1)-lo)//p+1):
            left=max(0,-((initial-lo-w*p)//h))
            right=min(width-1,(hi+w*p-initial)//h)
            direct+=max(0,right-left+1)
            wraps+=1
    assert direct==amount
    assert within==0 and (key==lo or not root.interval(lo,key-1))
    before = root.ap_queries
    bits = bits_at_singleton(root,key,increments,start)
    phase_queries = root.ap_queries-before
    assert phase_queries == 1+2*len(bits)
    address = ((key-start)*pow(h,-1,p))%p
    recombined = sum(b*(1<<j) for j,b in enumerate(bits[:48]))+sum(a*b for a,b in zip(extras,bits[48:]))
    assert address==recombined and root.point(key)==1
    print(f"large binary graph: 2^{len(bits)} trials, {len(learned)} learned root jumps, "
          f"first occupied width 2^{width_bits} after {width_bits-20} empty intervals; "
          f"input interval [{lo},{hi}] has {amount} assignments")
    print(f"  first root key {key}; all {len(bits)} bits reconstructed in {phase_queries} "
          f"root AP reads; no per-bit tables")


def and_graph(weights=None, *, all_wire_mask=False):
    # Seven independent trial bits (x,y,z,u,v,w,t). Equations force
    # z=x AND y and require (x,y)!=0; nonnegative slack bits are unique.
    rng = Random(91)
    if all_wire_mask:
        assert weights is None
        tie_weights = [rng.randint(1,14) for _ in range(7)]
        tie_base = 2*7**2+1
    else:
        wx,wy = rng.sample(range(1,15),2) if weights is None else weights
        tie_weights = [wx,wy,0,0,0,0,0]
        tie_base = 1+wx+wy
    # Positive low score is (q+2)*tie_base + wx*x + wy*y;
    # q=2x+2y-2z equals the SPD energy 2x^2+2y^2-2xy on valid bits.
    low0 = 2*tie_base
    inc = [a+w for a,w in zip((2*tie_base,2*tie_base,-2*tie_base,0,0,0,0),tie_weights)]
    sep = 7*tie_base
    low_max = sep-1
    consts=(0,0,1,-1)
    rows=((1,0,-1,-1,0,0,0),(0,1,-1,0,-1,0,0),
          (-1,-1,1,0,0,-1,0),(1,1,0,0,0,0,-1))
    offset = low0+sum(sep*8**i*c for i,c in enumerate(consts))
    inc = [v+sum(sep*8**i*row[j] for i,row in enumerate(rows)) for j,v in enumerate(inc)]
    return offset,inc,low_max,tuple(tie_weights)


def small_replay():
    p=2**61-1
    offset,inc,upper,weights = and_graph()
    root=binary_root_catalog(offset,inc,p)
    assert abs(offset)+sum(map(abs,inc))+upper < p
    hits=root.interval(0,upper)
    key,within=root.key_at_rank(0,upper,0)
    assert within==0
    picked=bits_at_singleton(root,key,inc,offset)
    assert picked[2]==(picked[0]&picked[1]) and (picked[0] or picked[1])

    # All checks below enumerate binary assignments independently, after selection.
    catalog={}
    for bits in product((0,1),repeat=len(inc)):
        x,y,z,u,v,w,t=bits
        score=(offset+sum(a*b for a,b in zip(inc,bits)))%p
        valid=bool((x or y) and z==(x&y) and u==x-z and v==y-z and
                   w==1-x-y+z and t==x+y-1)
        assert valid==(score<=upper)
        catalog.setdefault(score,[]).append(bits)
    assert hits==3 and picked==catalog[key][0] and key==min(catalog)
    checks=0
    for symbol,expected in catalog.items():
        measured=bit_marginals(root,symbol,inc)
        assert measured==(len(expected),tuple(sum(b[j] for b in expected) for j in range(len(inc))))
        checks+=1
    absent=next(r for r in range(upper) if r not in catalog)
    assert bit_marginals(root,absent,inc)==(0,(0,)*len(inc))

    # Append an actual zero increment. Every record doubles at its existing
    # key, so the physical bits remain fixed while the extra bit is unresolved.
    zero_inc=inc+[0]
    zero=binary_root_catalog(offset,zero_inc,p)
    assert zero.interval(0,upper)==2*hits
    for symbol,expected in catalog.items():
        n,original=bit_marginals(root,symbol,inc)
        assert bit_marginals(zero,symbol,zero_inc)==(2*n,tuple(2*x for x in original)+(n,))
    try:
        bits_at_singleton(zero,key,zero_inc,offset)
    except ValueError as error:
        assert str(error)=="unique transcript required"
    else:
        raise AssertionError("ambiguous dummy bit suppressed")
    assert root.interval(absent,absent)==0
    full_offset,wire_inc,wire_hi,wire_weights=and_graph(all_wire_mask=True)
    all_wires=binary_root_catalog(full_offset,wire_inc,p)
    wire_lo=2*len(wire_inc)**2+1
    assert all_wires.interval(wire_lo,wire_hi)==3
    wire_key,_=all_wires.key_at_rank(wire_lo,wire_hi,0)
    wire_bits=bits_at_singleton(all_wires,wire_key,wire_inc,full_offset)
    assert wire_bits==picked
    assert wire_key==wire_lo*4+sum(a*b for a,b in zip(wire_weights,wire_bits))
    print(f"  all-wire isolation: D={wire_lo}, weights={wire_weights}, "
          f"interval [{wire_lo},{wire_hi}] selects singleton {wire_key}")
    plain_offset,plain_inc,plain_hi,_=and_graph((0,0))
    unisolated=binary_root_catalog(plain_offset,plain_inc,p)
    plain_key,_=unisolated.key_at_rank(0,plain_hi,0)
    plain_count,plain_bits=bit_marginals(unisolated,plain_key,plain_inc)
    assert plain_count==3 and plain_bits[:3]==(2,2,1)
    print(f"  without tie weights: all three valid trials share key {plain_key}, "
          f"first three marked counts {plain_bits[:3]}")
    print(f"compiled AND graph: {2**len(inc)} independent assignments, {hits} valid, "
          f"weighted tie digits {weights[:2]}; selected signed objective key {key}, "
          f"physical bits {picked[:3]}, energy {2*picked[0]+2*picked[1]-2*picked[2]}")
    print(f"  all {checks} occupied root keys' seven marginals and an empty key checked; "
          f"zero-increment run checked eight marginals on each key and rejected singleton decoding")


class WrittenRoot:
    """Sorted unmarked integer histogram with interval counts and conditional ranks."""
    def __init__(self, records):
        self.keys = sorted(records)
        self.mass = [0]+list(accumulate(records[k] for k in self.keys))
        self.interval_queries = 0

    def interval(self, lo, hi):
        self.interval_queries += 1
        left = bisect_left(self.keys,lo)
        right = bisect_right(self.keys,hi)
        return self.mass[right]-self.mass[left]

    def key_at_rank(self, lo, hi, rank):
        # Bisection uses only the root interval oracle, even for 100-bit costs.
        if not 0 <= rank < self.interval(lo,hi):
            raise IndexError("empty interval or rank out of range")
        while lo < hi:
            mid = (lo+hi)//2
            left_mass = self.interval(lo,mid)
            if rank < left_mass:
                hi = mid
            else:
                lo,rank = mid+1,rank-left_mass
        return lo,rank


def full_metric_replay():
    n = 4
    scale = 2**100
    a,b = 5*scale+1,3*scale
    cap = a  # independent feasible vector e0
    inverse_denominator = a*a-2*b*b
    # U=J+J^T has U^2=2I, so G^-1=(aI-bU)/(a^2-2b^2).
    assert inverse_denominator>0 and inverse_denominator <= cap*a < 4*inverse_denominator
    agreement_radix = 8
    sep = 1+cap+4*a+8*b
    tag_mod = 9**n
    menus=[]
    for i in range(n):
        sign = -1 if i==n-1 else 1
        menu=[]
        for u,v in product((-1,0,1),repeat=2):
            tag=3*(u+1)+(v+1)
            local_energy=a*u*u + 2*b*sign*u*v
            agreement=agreement_radix**i*v-agreement_radix**((i-1)%n)*u
            menu.append(tag_mod*(local_energy+sep*agreement) + 9**i*tag)
        menus.append(menu)
    counts=Counter({0:1})
    stages=[]
    for menu in menus:
        nxt=Counter()
        for parent,count in counts.items():
            for item in menu:
                nxt[parent+item] += count
        counts=nxt
        stages.append(len(counts))
    assert stages==[9,81,729,6561] and all(v==1 for v in counts.values())
    root=WrittenRoot(counts)
    low,high=tag_mod,tag_mod*(cap+1)-1
    affordable=root.interval(low,high)
    least,within=root.key_at_rank(low,high,0)
    assert within==0
    minimum=least//tag_mod
    low,high=tag_mod*minimum,tag_mod*(minimum+1)-1
    number=root.interval(low,high)
    recovered=[]
    for rank in range(number):
        key,within=root.key_at_rank(low,high,rank)
        assert within==0
        tag=key%tag_mod
        edges=[]
        for _ in range(n):
            tag,literal=divmod(tag,9)
            u,v=divmod(literal,3)
            edges.append((u-1,v-1))
        assert tag==0 and all(edges[i][1]==edges[(i+1)%n][0] for i in range(n))
        recovered.append(tuple(u for u,v in edges))

    # A distinct implementation constructs the original full Gram matrix.
    J = [[0 for _ in range(n)] for _ in range(n)]
    for j in range(n):
        J[(j+1)%n][j]=(-1 if j==n-1 else 1)
    G = [[int(i==j)*a+b*(J[i][j]+J[j][i]) for j in range(n)] for i in range(n)]
    def energy(x):
        return sum(x[i]*G[i][j]*x[j] for i in range(n) for j in range(n))
    reference={x:energy(x) for x in product((-1,0,1),repeat=n) if any(x)}
    assert energy((1,0,0,0))==cap
    assert min(reference.values())==minimum==3*scale+3
    assert len(recovered)==len(set(recovered))==number==8
    assert set(recovered)=={x for x,q in reference.items() if q==minimum}
    assert affordable==sum(q<=cap for q in reference.values())
    print(f"full dyadic rank-one metric: 4 edges, {sum(stages)} constructed score records "
          f"over stages {stages}, 6561 full trials, {affordable} positive affordable words")
    print(f"  {root.interval_queries} integer root-interval queries; "
          f"q=3*2^100+3={minimum}, all {number} shortest words unranked from base-nine "
          f"tags and independently checked on all 81 ternary vectors")


if __name__=='__main__':
    started=perf_counter()
    large_replay()
    small_replay()
    full_metric_replay()
    print(f"elapsed {perf_counter()-started:.4f} s")
