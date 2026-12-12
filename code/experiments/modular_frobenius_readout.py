"""Verify small-characteristic Boolean counts at the ORIGINAL vector modulus."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from random import Random


def carry(exponents, multiplier, p):
    """Signed nearest carries with a declared polynomial move cap."""
    out = Counter(exponents)
    budget = (1+sum(abs(n) for n in out.values()))**2
    steps = 0
    while steps < budget:
        active = [a for a, n in out.items() if 2*abs(n)>multiplier]
        if not active:
            break
        a = min(active)
        n = out[a]
        q = (abs(n) + multiplier//2)//multiplier
        q = q if n > 0 else -q
        out[a] -= multiplier*q
        out[(a*multiplier)%p] += q
        steps += 1
    return {a:n for a,n in out.items() if n}, steps


def cyclic_convolution(left, right, p, ell):
    result = [0]*p
    for i,a in enumerate(left):
        for j,b in enumerate(right):
            result[(i+j)%p] += a*b
    return [v%ell for v in result]


def explicit_scalar_euler(weights, p, ell):
    """Entire line table to validate the identity on the small physical fixture."""
    before = Counter()
    for w in weights:
        before[2*w%p] += 1
        before[w%p] -= 1
    reduced, moves = carry(before,ell,p)
    result = [1]+[0]*(p-1)
    for a,n in reduced.items():
        poly = [0]*p
        if n>0:
            poly[0],poly[a] = 1,-1
        else:
            for j in range(p):
                poly[a*j%p] = -j*pow(p,-1,ell)%ell
        for _ in range(abs(n)):
            result = cyclic_convolution(result,poly,p,ell)
    correction = (pow(2,len(weights),ell)-sum(result))*pow(p,-1,ell)%ell
    return [(v+correction)%ell for v in result], correction, moves


def native_split():
    n,p,omega = 8,17,3
    assert pow(omega,n,p)==p-1
    weights = [pow(omega,i,p) for i in range(n)]
    # Physical signed digits of magnitude one, with both child residues prescribed.
    groups = [weights[::2],weights[1::2]]
    exact = Counter()
    for mask in range(1<<n):
        key = tuple(sum((2*((mask>>i)&1)-1)*weights[i]
                        for i in range(side,n,2))%p for side in (0,1))
        exact[key] += 1
    for ell in (2,3,5,7):
        sides = []
        for group in groups:
            values,_,_ = explicit_scalar_euler([2*w%p for w in group],p,ell)
            sides.append([values[(x+sum(group))%p] for x in range(p)])
        for x in range(p):
            for y in range(p):
                assert sides[0][x]*sides[1][y]%ell==exact[x,y]%ell
    print(f"native n=8 p=17: all {p*p} original two-child labels checked at 2,3,5,7; "
          f"{len(exact)} occupied signed classes")


def small_shell_peeling():
    n,p,ell=8,17,2
    weights=[pow(3,i,p) for i in range(n)]
    # One 4-site signed doubling cycle misses exactly one residue and gives
    # at most one completion per assignment of the other four signs.
    classes={min(w,p-w) for w in weights}
    cycle=set()
    w=1
    while min(w,p-w) not in cycle:
        cycle.add(min(w,p-w))
        w=2*w%p
    assert len(cycle)==4 and cycle<=classes and (1<<len(cycle))==p-1
    bound=1<<(n-len(cycle))
    cache={}
    def pin_count(pins):
        key=tuple(sorted(pins.items()))
        if key not in cache:
            offset=sum((2*pins[i]-1)*w if i in pins else -w
                       for i,w in enumerate(weights))
            remaining=[2*w%p for i,w in enumerate(weights) if i not in pins]
            table,_,_=explicit_scalar_euler(remaining,p,ell)
            cache[key]=table[(-offset)%p]
        return cache[key]

    emitted=[]
    all_masks=(1<<n)-1
    def remaining_count(pins):
        positions=sum(1<<i for i in pins)
        expected=sum(v<<i for i,v in pins.items())
        return (pin_count(pins)-sum((word&positions)==expected for word in emitted))%ell

    def witness():
        for depth in range(bound.bit_length()):
            for subset in combinations(range(n),depth):
                for values in range(1<<depth):
                    pins={i:(values>>j)&1 for j,i in enumerate(subset)}
                    if remaining_count(pins)!=1:
                        continue
                    word=0
                    for i in range(n):
                        bit=pins[i] if i in pins else remaining_count({**pins,i:1})
                        word|=bit<<i
                    score=sum((2*((word>>i)&1)-1)*w for i,w in enumerate(weights))
                    if word not in emitted and score%p==0:
                        return word
        return None

    while (found:=witness()) is not None:
        emitted.append(found)
    exact={word for word in range(all_masks+1)
           if sum((2*((word>>i)&1)-1)*w for i,w in enumerate(weights))%p==0}
    assert set(emitted)==exact and len(emitted)==bound and pin_count({})==0
    print(f"  original scalar parity fiber: one coefficient prime 2, raw count mod 2 zero; "
          f"all {len(emitted)} signed words recovered from {len(cache)} distinct pin queries")


def split_wrap(lo,hi,p):
    lo, hi = lo % p, hi % p
    if lo <= hi:
        return [(lo,hi)]
    return [(0,hi),(lo,p-1)]


def compressed_vector_count(t1,t2,p,cap1,cap2,ell):
    """On an ℓ^j−1 packet Lucas gives (−1)^u for every integer in [0,cap]."""
    # Diagonal doubling cycle contributes one full line plus a delta at zero.
    at_zero = ((-1)**(t1+t2))%ell if t1<=cap1 and t2<=cap2 else 0
    total = at_zero
    for a,b in split_wrap(t1-cap1,t1,p):
        for c,d in split_wrap(t2-cap2,t2,p):
            lo,hi = max(a,c),min(b,d)
            if lo<=hi:
                # Neither residual wraps inside either arc. The sum of
                # (t1-z mod p) and (t2-z mod p) changes by two per step.
                parity = ((t1-lo)%p+(t2-lo)%p)%2
                total += (-1 if parity else 1)*(hi-lo+1)
    return total%ell


def direct_count(t1,t2,p,cap1,cap2,pin=None,modulus=None):
    """Independent bounded register check (also prices a specified original bit)."""
    total = 0
    for x in range(cap1+1):
        z = (t1-x)%p
        y = (t2-z)%p
        if y>cap2:
            continue
        xways,yways = comb(cap1,x),comb(cap2,y)
        if pin is not None:
            slot,value = pin
            if slot<cap1:
                xways = comb(cap1-1,x-value) if 0<=x-value<=cap1-1 else 0
            elif slot<cap1+cap2:
                yways = comb(cap2-1,y-value) if 0<=y-value<=cap2-1 else 0
        # 2^61=p+1, so only residue zero has two physical registers.
        regs = [z,p] if z==0 else [z]
        if pin is not None and pin[0]>=cap1+cap2:
            j = pin[0]-cap1-cap2
            regs = [v for v in regs if ((v>>j)&1)==pin[1]]
        total += xways*yways*len(regs)
    return total if modulus is None else total%modulus


def large_vector():
    p, ell = (1<<61)-1, 3
    cap1,cap2 = 80,26
    # Independent axes with repeated bits; the original dependent line has 61
    # bits of directions 2^j*(1,1). Its nontrivial Fourier numerator telescopes.
    direct1,moves1 = carry({1:cap1},ell,p)
    direct2,moves2 = carry({1:cap2},ell,p)
    assert direct1 == {1:-1,81:1} and direct2 == {1:-1,27:1}
    diagonal = Counter()
    for j in range(61):
        a = pow(2,j,p)
        diagonal[2*a%p] += 1
        diagonal[a] -= 1
    assert all(v==0 for v in diagonal.values())
    assert (pow(2,61,ell)-1)*pow(p,-1,ell)%ell == 1

    rng = Random(132)
    targets = {(0,0),(80,0),(p-1,0),(0,p-1)}
    targets.update((rng.randrange(p),rng.randrange(p)) for _ in range(64))
    for _ in range(64):
        t = rng.randrange(p)
        targets.add((t,(t+rng.randrange(-90,35))%p))
    for t1,t2 in targets:
        assert compressed_vector_count(t1,t2,p,cap1,cap2,ell)==direct_count(
            t1,t2,p,cap1,cap2,modulus=ell)
    target = ((p-12345+cap1)%p,p-12345)
    count = direct_count(*target,p,cap1,cap2)
    assert count==1 and compressed_vector_count(*target,p,cap1,cap2,ell)==1
    slots = cap1+cap2+61
    recovered = [direct_count(*target,p,cap1,cap2,pin=(i,1),modulus=ell) for i in range(slots)]
    assert all(v in (0,1) for v in recovered)
    z = sum(bit<<j for j,bit in enumerate(recovered[cap1+cap2:]))
    word_key = ((sum(recovered[:cap1])+z)%p,(sum(recovered[cap1:cap1+cap2])+z)%p)
    assert word_key==target
    print(f"synthetic p=2^61−1: {slots} physical bits, {len(targets)} vector queries; "
          f"odd-binomial masses {cap1},{cap2} → 2,2 in {moves1+moves2} carries")
    print(f"  dependent diagonal has zero Euler mass and nonzero full-line correction; "
          f"{slots} modular marginal reads recovered the unique original target word")


if __name__=="__main__":
    native_split()
    small_shell_peeling()
    large_vector()
