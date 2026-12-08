"""Exact checks of guarded cyclotomic orientation families.

Run python3 experiments/guarded_tower_orientations.py. The degree-128
control exhausts all fractional cosets. The larger tests use modular
Fourier data and the block inequalities, without a quantum solver.
"""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from random import Random


def root(n, p):
    assert (p - 1) % (2*n) == 0 and all(p % i for i in range(2, isqrt(p) + 1))
    return next(w for w in range(2, p) if pow(w, n, p) == p - 1)


def place(n, d, guard, counts):
    """Place disjoint positive-site cylinders, deepest first."""
    used, groups = set(), []
    for level in reversed(range(len(counts))):
        width = (n//d) >> level
        found = 0
        for parent in range(width//2):
            for slot in (parent, parent + width//2):
                cylinder = range(slot, n//d, width)
                if slot >= guard and all(i not in used for i in cylinder):
                    groups.append((level, slot))
                    used.update(cylinder)
                    found += 1
                    break
            if found == counts[level]:
                break
        assert found == counts[level]
    return sorted(groups)


def sites(n, d, groups, signs, level=0):
    degree, occupied = n >> level, set()
    for (birth, slot), sign in zip(groups, signs, strict=True):
        if birth < level:
            continue
        modulus = 2*(n >> birth)
        initial = sign*(1 + 2*d*slot) % modulus
        fiber = set(range(initial, 2*degree, modulus))
        assert occupied.isdisjoint(fiber)
        occupied.update(fiber)
    return occupied


def verify(n, d, p, guard, groups, counts):
    assert (guard + 1)**d > p**4
    positive = sites(n, d, groups, [1]*len(groups))
    envelope = positive | {-i % (2*n) for i in positive}
    assert len(envelope) == 2*len(positive)
    for sign in (-1, 1):
        assert all(sign*(1 + 2*d*k) % (2*n) not in envelope for k in range(guard))
    assert all(i % (2*d) in (1, 2*d-1) for i in envelope)
    for level, count in enumerate(counts):
        degree = n >> level
        peers = [slot for birth, slot in groups if birth == level]
        assert len({slot % (degree//(2*d)) for slot in peers}) == count
        assert p**(2*count) < 2**degree
    return len(positive), len(envelope)


def fold(n, d, groups, signs, counts):
    occupied = sites(n, d, groups, signs)
    defects = []
    for level in range(len(counts)):
        degree = n >> level
        child = {i for i in occupied if i < degree and i + degree in occupied}
        defects.append(len(occupied) - 2*len(child))
        assert child == sites(n, d, groups, signs, level + 1)
        occupied = child
    assert not occupied and defects == counts


def small():
    n, d, p, guard = 128, 16, 257, 4
    w = root(n, p)
    groups = [(0, 4), (0, 5)]
    verify(n, d, p, guard, groups, [2])
    print(f"small n={n}, p={p}, root={w}, guard={guard}")
    for signs in product((1, -1), repeat=2):
        poles = sorted(sites(n, d, groups, signs))
        rows = [[pow(w, -a*i, p) for i in range(n)] for a in poles]
        # Signed rotation sets the first active amplitude to 1 because
        # each pole generates F_p^*. Every orbit has size 2n.
        reps = [(1, v) for v in range(p)] + [(0, 1)]
        assert p-1 == 2*n and len(reps)*2*n == p*p-1
        energies = []
        for u, v in reps:
            centered = [((u*x + v*y + p//2) % p) - p//2
                        for x, y in zip(*rows, strict=True)]
            energies.append(sum(k*k for k in centered))
        least = Fraction(min(energies), p*p)
        assert least > 1
        print(f"  signs={signs} fractional cosets={p*p-1} least fractional={least} "
              f"minimum=1 shortest words={2*n}")


def fft(values, root_of_unity, p):
    """Finite-field DFT at successive positive powers of root_of_unity."""
    a, n, j = list(values), len(values), 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    width = 2
    while width <= n:
        step = pow(root_of_unity, n//width, p)
        for start in range(0, n, width):
            factor = 1
            for k in range(start, start + width//2):
                u, v = a[k], factor*a[k + width//2] % p
                a[k], a[k + width//2] = (u+v) % p, (u-v) % p
                factor = factor*step % p
        width *= 2
    return a


def all_pole_word(n, d, p, w, occupied, guard):
    spectrum = [0]*n
    for i in occupied:
        spectrum[(i-1)//2] = i % (p-1) + 1
    inv = pow(n, -1, p)
    vals = fft(spectrum, pow(w, -2, p), p)
    coeff = [(v*inv*pow(w, -i, p) + p//2) % p - p//2 for i, v in enumerate(vals)]
    assert fft([v*pow(w, i, p) % p for i, v in enumerate(coeff)], w*w % p, p) == spectrum
    e, active = n//d, []
    for sign in (1, -1):
        beta = pow(w, sign*e, p)
        row = [sum(coeff[i+j*e]*pow(beta, j, p) for j in range(d)) % p for i in range(e)]
        active.append(sum(bool(v) for v in row))
    assert min(active) > guard
    for i in range(e):
        numerator = sum(v*v for v in coeff[i::e])
        assert not numerator or numerator**d >= p**(2*d-4)
    return Fraction(sum(v*v for v in coeff), p*p), active


def large():
    n, d, p, s, guard = 16384, 16, 65537, 4, 16
    w, counts = root(n, p), []
    for birth in range(s):
        degree = n >> birth
        k = degree//80
        while p**(5*k) > 2**degree:
            k -= 1
        assert p**(5*(k+1)) > 2**degree
        counts.append(k)
    groups = place(n, d, guard, counts)
    size, envelope = verify(n, d, p, guard, groups, counts)
    rng = Random(20261206)
    signs = [rng.choice((1, -1)) for _ in groups]
    for mask in ([1]*len(groups), [-1]*len(groups), [(-1)**j for j in range(len(groups))], signs):
        fold(n, d, groups, mask, counts)
    energy, active = all_pole_word(n, d, p, w, sites(n, d, groups, signs), guard)
    assert energy > 1
    assert 3**n < p**(2*size) and 100**n*p**(2*size) < 301**n
    print(f"large n={n}, p={p}, root={w}, d={d}, edge counts={counts}")
    print(f"  masks=2^{len(groups)}, poles={size}, envelope={envelope}, "
          f"guard={guard} per fiber, {guard+1}^4={int((guard+1)**4)}>{p}")
    print(f"  minimum=1 shortest words={2*n}, normalized={p}^({2*size}/{n}) in (3,301/100)")
    print(f"  mixed mask, all-pole word energy={energy}, nonzero lower evaluations={active}")


def grouped():
    n, d, p, s, k, m = 2**20, 128, 23068673, 5, 2, 2
    w = root(n, p)
    # Distinct base pairs make every contraction independent of the signs.
    bases = [2*i + 1 for i in range(s*m)]
    assert len({a % (2*d) for u in bases for a in (u, -u)}) == 2*len(bases)
    table = [0]*(s + k - 1)
    size = 0
    mixed = set()
    for job, u in enumerate(bases):
        birth = job//m
        width = (n//d) >> birth
        missing = width >> k
        stop = width - missing
        totals = []
        for sign in (1, -1):
            active = {sign*(u + 2*d*i) % (2*n) for i in range(n//d) if i % width < stop}
            if sign == (-1)**job:
                assert mixed.isdisjoint(active)
                mixed.update(active)
            initial_size = len(active)
            row = []
            for l in range(len(table)):
                degree = n >> l
                child = {i for i in active if i < degree and i + degree in active}
                row.append(len(active) - 2*len(child))
                active = child
            assert not active
            totals.append(row)
        assert totals[0] == totals[1] == [missing if birth <= l < birth+k else 0
                                          for l in range(len(table))]
        table = [x+y for x,y in zip(table, totals[0], strict=True)]
        size += initial_size
    actual = mixed
    for l, cost in enumerate(table):
        degree = n >> l
        child = {i for i in actual if i < degree and i+degree in actual}
        assert len(actual) - 2*len(child) == cost
        assert p**(2*cost) < 2**degree
        actual = child
    assert not actual and len(mixed) == size == sum(t*(2**l) for l,t in enumerate(table))
    windows = [((n//d) >> j) >> k for j in range(s)]
    for j, t in enumerate(windows):
        assert (1+t)**d > p**(2*m*(s-j))
    exponent = Fraction(2*size, n)
    assert 7**exponent.denominator < p**exponent.numerator < 8**exponent.denominator
    print(f"grouped n={n}, p={p}, root={w}, d={d}, masks=2^{s*m}, actual poles={size}")
    print(f"  actual defect exponents={table}, missing-window lengths={windows}")
    print(f"  all {s} energy gates and {len(table)} exact edge gates pass; minimum=1 "
          f"shortest words={2*n}, normalized={p}^({exponent}) in (7,8)")


def two_scale():
    """Exact large-degree interval, prime, and local-gate certificates."""
    n, log_n, d, d_mid = 2**24, 24, 16, 1024
    rows = [(1, 4, 1107296257, {2:25, 3:1, 11:1}),
            (1, 8, 719763219656212481, {2:25, 5:1, 7:1, 612874729:1}),
            (4, 8, 10983170899969, {2:27, 3:1, 27277:1})]
    for cap, power, p, factors in rows:
        assert all(all(q % v for v in range(2, isqrt(q)+1)) for q in factors)
        assert prod(q**s for q,s in factors.items()) == p-1
        # Lucas primality certificate using the complete, verified p-1 factorization.
        base = next(a for a in range(2,1000) if pow(a,p-1,p)==1 and
                    all(gcd(pow(a,(p-1)//q,p)-1,p)==1 for q in factors))
        w = pow(base,(p-1)//(2*n),p)
        assert pow(w,n,p)==p-1 and (p-1) % (2*n)==0
        assert (pow(5,n,p) + pow(3,n,p)) % p
        endpoint = Fraction(n,4096*cap*log_n)**power
        assert endpoint < p <= 2*endpoint
        t = 1
        while t**power < cap**power*p:
            t += 1
        e = n//d
        assert (t+1)**power > cap**power*p
        if power == 4:
            k = e//(16*log_n)
            total = 2*(e-t-k) + k
            assert p**(64*k) < 2**n
            kind = "visible"
        else:
            e_mid = n//d_mid
            k = e_mid//4
            total = e-t+k
            assert (e_mid-k+1)**d_mid > cap**d_mid*p**(2*d_mid//d+4)
            assert p**(2*k) < 2**n
            kind = "coprime"
        ratio = Fraction(2*total,n)
        print(f"two-scale {kind}: n={n}, E={cap}, p={p}, certified root={w}, "
              f"main guard={t}, fine bits={k}, exact normalized coefficient minimum=p^({ratio})")


if __name__ == "__main__":
    small()
    large()
    grouped()
    two_scale()
