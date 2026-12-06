"""Rare native pivot counts and a large two-direction cyclic Green readout."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, isqrt

from flint import fmpz_mod_poly_ctx, nmod_mat
from packed_graph_moments import power_sums


def translate(seq, step, prime):
    return [sum(comb(k, j)*pow(step, k-j, prime)*seq[j] for j in range(k+1)) % prime
            for k in range(len(seq))]


def diff(seq, step, prime):
    return [(x-y) % prime for x, y in zip(seq, translate(seq, step, prime))]


def recurrence(seq, prime):
    # Berlekamp-Massey, coefficients in order 1,C1,...,Cd.
    current, base, length, since, last = [1], [1], 0, 1, 1
    for at, value in enumerate(seq):
        discrepancy = (value + sum(current[i]*seq[at-i] for i in range(1, length+1))) % prime
        if not discrepancy:
            since += 1
            continue
        previous = current[:]
        factor = discrepancy*pow(last, -1, prime) % prime
        current += [0]*max(0, since+len(base)-len(current))
        for j, coeff in enumerate(base):
            current[j+since] = (current[j+since] - factor*coeff) % prime
        if 2*length <= at:
            length, base, last, since = at+1-length, previous, discrepancy, 1
        else:
            since += 1
    return current[:length+1]


def prony(seq, prime, cap):
    rec = recurrence(seq, prime)
    size = len(rec)-1
    if size > cap:
        raise ValueError("support budget")
    if not size:
        return {}
    ctx = fmpz_mod_poly_ctx(prime)
    poly = ctx(rec[::-1])
    roots = [int(r) for r,m in poly.roots() if m == 1]
    if len(roots) != size:
        raise ValueError("non-grid or repeated roots")
    # Lagrange cardinal polynomial integrated against the first moments.
    result = {}
    for root in roots:
        quotient = poly // ctx([-root, 1])
        denom = int(quotient(root))
        weight = sum(int(quotient[j])*seq[j] for j in range(size))*pow(denom, -1, prime) % prime
        result[root] = (weight + prime//2) % prime - prime//2
    assert [sum(w*pow(x,j,prime) for x,w in result.items())%prime for j in range(len(seq))] == seq
    assert sum(result.values()) == 0
    return result


def floor_moments(n, mod, slope, offset):
    """Sum F_i, i F_i, F_i^2 on 0<=i<n, F_i=floor((a i+b)/m)."""
    qa,a = divmod(slope,mod)
    qb,b = divmod(offset,mod)
    s1, s2 = n*(n-1)//2, n*(n-1)*(2*n-1)//6
    sy = siy = sy2 = 0
    ymax = (a*(n-1)+b)//mod if n else 0
    if a and ymax:
        st,sjt,st2 = floor_moments(ymax, a, mod, mod-b+a-1)
        sy = ymax*n - st
        siy = ymax*s1 - (st2-st)//2
        sy2 = n*ymax*ymax - 2*sjt - st
    return (qa*s1 + qb*n + sy, qa*s2 + qb*s1 + siy,
            qa*qa*s2 + qb*qb*n + 2*qa*qb*s1 + 2*qa*siy + 2*qb*sy + sy2)


def green2(s, h1, h2, prime):
    inv = pow(h2,-1,prime)
    a,b = (-h1*inv)%prime, (s*inv)%prime
    c = (prime-1)//2
    pj, pj2 = prime*c, prime*(prime-1)*(2*prime-1)//6
    _, sjf, _ = floor_moments(prime, prime, a, b)
    jz = a*pj2 + b*pj - prime*sjf
    return Fraction(jz - prime*c*c, prime*prime)


def candidate_steps(known_difference, prime, cap):
    # A (K+1)-square Hankel minor has degree at most K(K+1).
    degree = cap*(cap+1)
    vals = []
    for step in range(degree+1):
        seq = diff(known_difference, step, prime)
        vals.append(int(nmod_mat([[seq[i+j] for i in range(cap+1)]
                                   for j in range(cap+1)], prime).det()))
    ctx = fmpz_mod_poly_ctx(prime)
    poly, basis = ctx([0]), ctx([1])
    for j in range(degree+1):
        poly += vals[0]*basis
        vals = [(z-y)%prime for y,z in zip(vals,vals[1:])]
        basis = basis*ctx([-j,1])*pow(j+1,-1,prime)
    assert poly  # uninformative minors need a different branch
    return sorted(int(root) for root,_ in poly.roots() if root)


def sparse_diff(terms, step, prime):
    result = Counter(terms)
    for x, weight in terms.items():
        result[(x+step)%prime] -= weight
    return {x:y for x,y in result.items() if y}


def large_box():
    p = 2**61-1
    width, stride, cap = 2**25, 2**29, 4
    top = 2*cap+1
    sums = [v%p for v in power_sums(0,width-1,top)]
    raw = [sum(comb(j,i)*sums[i]*sums[j-i]*pow(stride,j-i,p) for i in range(j+1))%p
           for j in range(top+1)]
    known_difference = diff(raw,1,p)
    roots = candidate_steps(known_difference,p,cap)
    accepted = {}
    for step in roots:
        try:
            proposed = prony(diff(known_difference,step,p),p,cap)
        except ValueError:
            continue
        # The input AP graph admits a deterministic sparse polynomial identity.
        rhs = sparse_diff(sparse_diff(sparse_diff({0:1},step,p),width,p),width*stride,p)
        if sparse_diff(proposed,stride,p) == rhs:
            accepted[step] = proposed
    assert set(accepted) == {stride,p-stride}
    atoms = accepted[min(accepted)]
    print(f"unknown second direction: {len(roots)} nonzero Hankel roots, "
          f"{len(accepted)} certified signed steps; canonical {min(accepted)}")
    assert atoms == {0:1, width:-1, stride*width:-1, (stride+1)*width:1}
    for symbol, expect in [(0,1),(stride*123456+76543,1),(width,0),(stride*width,0)]:
        value = Fraction(width*width,p)+sum(v*green2(symbol-x,1,stride,p) for x,v in atoms.items())
        assert value == expect
    print(f"two-direction model: p={p}, mass=2^50, four learned corners, "
          "four exact reads including an interior bin of mass 2^-50; no p-array")


def native_replay():
    n,p,w = 4,41,3
    upper = 1+min(w,p-w)**2  # from X-w
    cap = 12
    top = 2*cap+1
    def table(energy, mark):
        # Mark tuple contains zero, one, or two physical site indices.
        by_energy = [[0]*(top+1) for _ in range(energy+1)]
        by_energy[0][0] = 1
        exact_total = [1]+[0]*energy
        for i in range(1,n):
            following = [[0]*(top+1) for _ in by_energy]
            totals = [0]*(energy+1)
            for used,row in enumerate(by_energy):
                if not exact_total[used]:
                    continue
                for z in range(isqrt(energy-used)+1):
                    factor = z**mark.count(i)
                    if not factor:
                        continue
                    add_to = following[used+z*z]
                    incoming = translate(row,z*pow(w,i,p),p)
                    totals[used+z*z] += exact_total[used]*factor
                    for j,value in enumerate(incoming):
                        add_to[j] = (add_to[j]+factor*value)%p
            by_energy,exact_total = following,totals
        return exact_total[energy], prony(diff(by_energy[energy],1,p),p,cap)

    @cache
    def model(e,mark=()):
        return table(e,mark)

    def read(mod,r):
        total, atoms = mod
        num = total+sum(v*((p-1)//2-(r-x)%p) for x,v in atoms.items())
        count,rem=divmod(num,p)
        assert rem==0 and count>=0
        return count

    def lifts(e,r):
        count = read(model(e),r)
        if not e:
            return [(0,)*(n-1)] if count else []
        words = set()
        for i in range(1,n):
            denom = read(model(e,(i,)),r)
            if not denom:
                continue
            ratios = [Fraction(read(model(e,tuple(sorted((i,j)))),r),denom) for j in range(1,n)]
            assert all(x.denominator==1 for x in ratios)
            word = tuple(map(int,ratios))
            assert sum(x*x for x in word)==e and sum(x*pow(w,j,p) for j,x in enumerate(word,1))%p==r
            words.add(word)
        assert len(words)==count
        return list(words)

    queries=0
    for budget in range(1,upper+1):
        candidates=[]
        for c in range(1,isqrt(budget)+1):  # orient the pivot positive
            for e in range(budget//2+1):
                for f in range(min(budget//2,budget-c*c-e)+1):
                    left, right = model(e), model(f)
                    boundaries = sorted({0,p,*left[1],*((x-c)%p for x in right[1])})
                    for lo,hi in zip(boundaries,boundaries[1:]):
                        queries+=1
                        # On this whole segment the two count histograms are constant.
                        mult=(hi-lo)*read(left,lo)*read(right,lo+c)
                        if mult:
                            candidates.append((mult,lo,hi,c,e,f))
        if candidates:
            break
    else:
        raise AssertionError("incumbent should have a signed crossing")
    # Unrank all retained records on this small fixture to check the sampler.
    words=Counter()
    for mult,lo,hi,c,e,f in candidates:
        generated=0
        for a in range(lo,hi):
            for x in lifts(e,a):
                for y in lifts(f,(a+c)%p):
                    word=(c,)+tuple(u-v for u,v in zip(x,y))
                    assert sum(z*z for z in word)==budget
                    assert sum(z*pow(w,i,p) for i,z in enumerate(word))%p==0
                    words[word]+=1
                    generated+=1
        assert generated==mult
    ref = min(sum(x*x for x in t) for t in product(range(-isqrt(upper),isqrt(upper)+1),repeat=n)
              if any(t) and sum(x*pow(w,i,p) for i,x in enumerate(t))%p==0)
    assert budget==ref==7
    # Reversible rank cleanup is unambiguous on the oriented crossing set.
    assert all(multiplicity == 1 for multiplicity in words.values())
    def orbit(word):
        entries = []
        for _ in range(2*n):
            entries.append(word)
            word = (-word[-1],) + word[:-1]
        assert len(set(entries)) == 2*n
        return entries
    reps = [v for v in words if v == min(t for t in orbit(v) if t in words)]
    expanded = [t for v in reps for t in orbit(v)]
    full_ground = {z for z in product(range(-isqrt(budget),isqrt(budget)+1),repeat=n)
                   if sum(x*x for x in z)==budget and sum(x*pow(w,i,p) for i,x in enumerate(z))%p==0}
    assert set(expanded) == full_ground and len(expanded) == len(full_ground)
    print(f"native n4 p41: q{budget}, {len(words)} distinct physical outputs, "
          f"{sum(words.values())} rare matched records, {queries} segment prices, "
          f"{model.cache_info().currsize} recovered count/coordinate models; input bound {upper}; "
          f"uniform signed expansion covers all {len(expanded)} shortest words")


def double_fiber():
    # Explicit cheap-energy supplier for the degree-16 example.
    n,p,w = 16,1153,194
    seen = {}
    for i,j in combinations(range(1,n),2):
        seen.setdefault((pow(w,i,p)+pow(w,j,p))%p,[]).append({i,j})
    # Form the count and coordinate-mark functions directly from the 105
    # cheap physical pairs; acquire the doubled key via a jump-model segment.
    hist = {r:len(supports) for r,supports in seen.items()}
    atoms = sparse_diff(hist,1,p)
    boundaries = sorted({0,p,*atoms})
    total = sum(hist.values())
    collision_mass, picked = 0, None
    for lo,hi in zip(boundaries,boundaries[1:]):
        num = total+sum(weight*((p-1)//2-(lo-x)%p) for x,weight in atoms.items())
        count,extra=divmod(num,p)
        assert not extra
        mass = (hi-lo)*count*(count-1)
        collision_mass += mass
        if mass and picked is None:
            picked = lo
    assert picked is not None
    r, supports = picked, seen[picked]
    first = [sum(i in s for s in supports) for i in range(1,n)]
    recovered = {frozenset(j for j in range(1,n) if sum(i in s and j in s for s in supports))
                 for i in range(1,n) if first[i-1]}
    assert recovered == set(map(frozenset,supports)) and len(recovered)==2
    a,b = recovered
    assert not a&b and (sum(pow(w,i,p) for i in a)-sum(pow(w,i,p) for i in b))%p==0
    # No native word below energy four, checked independently in the full lattice.
    for k in (1,2,3):
        assert all(sum(t*pow(w,i,p) for i,t in zip(idx,sgn))%p
                   for idx in combinations(range(n),k) for sgn in product((-1,1),repeat=k))
    print(f"native n16 p1153: {collision_mass} ordered collisions, double key {r}, moment readout "
          f"{sorted(a)} versus {sorted(b)}, q4 without matching a second exterior key")


if __name__ == '__main__':
    large_box()
    native_replay()
    double_fiber()
