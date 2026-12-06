"""Exact triangular-grid replay for three nonzero multiplier digits.

Run: python3 -B experiments/sparse_grid_coupling.py (standard Python 3.10+).
The small cases enumerate signed CVP balls and exact modular outputs. The
larger case uses sparse signed residues and an independent graph row DP.
With N marked input sites, an independent set of size h improves the squared
distance from the all-zero word by h/(8N). Leaving the signed Boolean choices
costs at least one above their coordinate minimum, whereas all rewards together
are at most 1/8. The literal comparison enumerates the whole signed output face.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
from random import Random

FAMILIES = ((2, "2^n"), (2, "2^n+1"), (3, "(3^n+1)/2"))
SHIFTS = ((0, 0), (1, 0), (0, 1))


def modulus(b, family, n):
    return (1 << n) if family == "2^n" else (b**n+1)//(2 if b == 3 else 1)


def grid_edges(points):
    edges = []
    for u, v in combinations(points, 2):
        dx, dy = u[0]-v[0], u[1]-v[1]
        if dx*dx+dx*dy+dy*dy == 1:
            edges.append((u, v))
    return edges


def footprint(points):
    return {(i+x, j+y) for i, j in points for x, y in SHIFTS}


def place(site, k, n):
    i, j = site
    turns, t = divmod(i+k*j, n//2)
    return 2*t, (-1 if turns % 2 else 1)


def choose(b, family, n, box_side, first=None):
    """Find a collision-free unit multiplier for the entire declared box."""
    # Input box is [0,box_side]^2. Its one-step enlargement is protected.
    square = [(i, j) for i in range(box_side+2) for j in range(box_side+2)]
    q, m = modulus(b, family, n), n//2
    if family == "2^n":
        k = box_side+2
        assert max(i+k*j for i, j in square) < m
        return k, 0, 0
    first = 3*m//4 if first is None else first
    collisions = nonunits = 0
    for step in range(m):
        k = (first+step) % m
        if len({(i+k*j) % m for i, j in square}) != len(square):
            collisions += 1
            continue
        if gcd(1+b*b+b**(2*k), q) != 1:
            nonunits += 1
            continue
        return k, collisions, nonunits
    raise ArithmeticError("No admissible slope")


def contribution(site, b, k, n):
    pos, sign = place(site, k, n)
    return sign*b**pos


def signed_sum(sites, b, k, n):
    return sum(contribution(p, b, k, n) for p in sites)


def zero_energy(sites):
    size = len(sites)
    return Fraction(len(footprint(sites)), 4)+size*(Fraction(1, 2)+Fraction(1, 16*size))**2


def subsets(items):
    out = [frozenset()]
    for x in items:
        out.extend(s | {x} for s in tuple(out))
    return out


def signed_ball():
    # Only actual occupied sites must be distinct for this small physical check.
    n = 16
    sites = {(0, 0), (0, 1)}
    outputs = footprint(sites)
    for b, family in FAMILIES:
        k = 3 if family == "2^n" else 5
        q = modulus(b, family, n)
        a = 1+b*b+b**(2*k)
        assert gcd(a, q) == 1 and len({place(p, k, n)[0] for p in outputs}) == len(outputs)
        scale = 16*len(sites)
        target = [0]*(2*n)
        for p in outputs:
            pos, sig = place(p, k, n)
            target[pos] = sig*(scale//2)
        for p in sites:
            pos, sig = place(p, k, n)
            target[n+pos] = sig*(scale//2+1)
        cap = sum(t*t for t in target)
        tail = [0]*(2*n+1)
        for j in reversed(range(2*n)):
            tail[j] = tail[j+1]+min(abs(target[j]), scale-abs(target[j]))**2
        syndrome = [b**j for j in range(n)]+[-a*b**j for j in range(n)]
        costs = Counter()

        def visit(j, left, residue):
            if j == 2*n:
                if residue % q == 0:
                    costs[cap-left] += 1
                return
            width = isqrt(left-tail[j+1])
            for v in range((target[j]-width+scale-1)//scale, (target[j]+width)//scale+1):
                visit(j+1, left-(scale*v-target[j])**2, residue+syndrome[j]*v)

        visit(0, cap, 0)
        best = Fraction(min(costs), scale**2)
        assert best == zero_energy(sites)-Fraction(1, 16) and costs == {min(costs): 2, cap: 1}
        print(f"physical {family}: n={n}, k={k}, A={a}, distance^2={best}, ties=2")


def rejected_unit_control():
    """A polynomial-bit proof of an actual rejected trial at a large dyadic degree."""
    n, b = 1 << 126, 3
    divisor = 5*(1 << 127)+1
    k = 16019418841996072368582803604750181082
    assert 0 <= k < n//2 and divisor % 2 == 1
    assert pow(b, n, divisor) == divisor-1
    assert (1+b*b+pow(b, 2*k, divisor)) % divisor == 0
    box = [(i, j) for i in range(13) for j in range(13)]
    assert len({place(p, k, n)[0] for p in box}) == len(box)
    print(f"nonunit (3^n+1)/2: n=2^126, k={k}, 169 distinct sites, common divisor={divisor}")


def literal():
    points = [(i, j) for j in range(3) for i in range(2)]
    edges = grid_edges(points)
    inputs = subsets(points)
    outputs = sorted(footprint(points))
    candidates = subsets(outputs)
    n = 128
    for b, family in FAMILIES:
        k, collisions, nonunits = choose(b, family, n, 2)
        q, a = modulus(b, family, n), 1+b*b+b**(2*k)
        assert gcd(a, q) == 1
        words = {signed_sum(s, b, k, n) % q: s for s in candidates}
        assert len(words) == len(candidates)
        products = [words.get(a*signed_sum(s, b, k, n) % q) for s in inputs]
        triples = sum(any(sum((x-i, y-j) in s for i, j in SHIFTS) == 3 for x, y in outputs)
                      for s in inputs)
        negative = sum(place(p, k, n)[1] < 0 for p in outputs)
        assert triples > 0 and (family == "2^n" or negative > 0)
        checks = winners = 0
        for active in inputs[1:]:
            allowed = footprint(active)
            feasible = []
            truth = []
            for s, physical in zip(inputs, products):
                if not s <= active:
                    continue
                checks += 1
                if physical is not None and physical <= allowed:
                    assert physical == footprint(s)
                    feasible.append(s)
                if all(u not in s or v not in s for u, v in edges):
                    truth.append(s)
            assert feasible == truth
            alpha = max(map(len, truth))
            costs = [zero_energy(active)-Fraction(len(s), 8*len(active)) for s in feasible]
            assert min(costs) == zero_energy(active)-Fraction(alpha, 8*len(active))
            winners += costs.count(min(costs))
        assert checks == 3**len(points)-1
        print(f"literal {family}: n={n}, k={k}, 63 targets, {checks} selectors, {triples} triple "
              f"overlaps, {negative} negative sites, {len(words)} output residues, "
              f"{winners} minimizers, rejected={collisions} collisions/{nonunits} nonunits")


def row_oracle(rows):
    """Return a largest independent set, from planar row adjacency alone."""
    states = {0: (0, ())}
    for available in rows:
        nxt = {}
        for mask in range(1 << available.bit_length()):
            if mask & ~available or mask & (mask << 1):
                continue
            score, chosen = max(entry for prev, entry in states.items()
                                if not (prev & (mask | (mask << 1))))
            nxt[mask] = (score+mask.bit_count(), chosen+(mask,))
        states = nxt
    alpha, masks = max(states.values())
    return alpha, {(x, y) for y, mask in enumerate(masks) for x in range(mask.bit_length())
                   if mask >> x & 1}


def sparse():
    random = Random(20261205)
    rows = [random.randrange(1, 1 << 8) for _ in range(12)]
    points = {(i, j) for j, row in enumerate(rows) for i in range(8) if row >> i & 1}
    edges = grid_edges(sorted(points))
    alpha, witness = row_oracle(rows)
    assert len(witness) == alpha and all(u not in witness or v not in witness for u, v in edges)
    tests = [set(), witness, points]
    tests.extend({p for p in sorted(points) if random.randrange(3) == 0} for _ in range(48))
    # One fixed layout works for all target graphs in [0,s]^2; n is O(s^2).
    s = 11
    n = 1 << (max(64, 64*(s+1)**2)-1).bit_length()
    m = n//2
    # At each nonzero vertical difference v, gcd(v,m) must divide the
    # horizontal difference u, which bounds the total by 3*(s+1)^2.
    bad = set()
    for v in range(1, s+2):
        g = gcd(v, m)
        for u in range(-s-1, s+2):
            if u % g == 0:
                root = (-u//g)*pow(v//g, -1, m//g) % (m//g)
                bad.update(range(root, m, m//g))
    box = [(i, j) for i in range(s+2) for j in range(s+2)]
    brute_bad = {k for k in range(m) if len({(i+k*j) % m for i, j in box}) < len(box)}
    assert bad == brute_bad and len(bad) <= 3*(s+1)**2
    print(f"fixed box [0,{s}]^2: n={n}, {len(bad)} of {m} slopes collide on its enlargement")
    outputs = footprint(points)
    for b, family in FAMILIES:
        k, collisions, nonunits = choose(b, family, n, s)
        q = modulus(b, family, n)
        assert gcd(1+b*b+b**(2*k), q) == 1
        for selected in tests:
            counts = Counter((x+i, y+j) for x, y in selected for i, j in SHIFTS)
            independent = not any(u in selected and v in selected for u, v in edges)
            assert (max(counts.values(), default=0) <= 1) == independent
            # Multiply the three monomials by each actual signed input entry.
            # Reduce exponents modulo n before comparing with the planar sums.
            physical = Counter()
            for site in selected:
                pos, sign = place(site, k, n)
                for shift in (0, 2, 2*k):
                    turns, reduced = divmod(pos+shift, n)
                    assert family != "2^n" or turns == 0
                    physical[reduced] += (-1 if turns % 2 else 1)*sign
            expected = {}
            for site, count in counts.items():
                pos, sign = place(site, k, n)
                expected[pos] = sign*count
            assert dict(physical) == expected
        neg = sum(place(p, k, n)[1] < 0 for p in outputs)
        assert family == "2^n" or neg
        print(f"sparse {family}: n={n}, k={k}, {len(points)} sites, {len(edges)} edges, alpha={alpha}, "
              f"distance^2={zero_energy(points)-Fraction(alpha, 8*len(points))}, "
              f"{len(tests)} selectors, {neg} negative sites, rejected={collisions}/{nonunits}")


if __name__ == "__main__":
    signed_ball()
    literal()
    rejected_unit_control()
    sparse()
