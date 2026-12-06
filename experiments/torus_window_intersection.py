"""Intersect split-evaluation projective cosets from independent native LLL seeds.

On an untouched quartic orbit, normalize every evaluation by that at its first
root. The finite replay builds a discrete logarithm table of size p. All
exponents are unrestricted integers. Integral HNF determines existence and
cardinality before listing the signatures of intersections of size at most 8.
The input-dependent menus use all single binomials; the positive fixture
also includes binomial pairs with one factor 1+X or 1-X.
"""

from collections import Counter
from itertools import combinations_with_replacement
from math import gcd, prod

from flint import fmpz, fmpz_mat
from folded_anchor_windows import native_basis, reduce_rows
from skew_product_path_basis import direct_ball
from skew_product_windows import ball, energy, evaluate, root_cycles


def logarithms(p):
    order = p - 1
    factors = [int(q) for q, _ in fmpz(order).factor()]
    base = next(
        g for g in range(2, p) if all(pow(g, order // q, p) != 1 for q in factors)
    )
    logs = [-1] * p
    x = 1
    for k in range(order):
        logs[x] = k
        x = x * base % p
    assert x == 1 and min(logs[1:]) == 0
    return base, logs


def profile(values, logs, order):
    if not all(values):
        return None
    return tuple((logs[x] - logs[values[0]]) % order for x in values[1:])


def lattice(generators, order):
    d = len(generators[0])
    rows = list(generators) + [
        tuple(order * int(i == j) for i in range(d)) for j in range(d)
    ]
    h = fmpz_mat(rows).hnf()
    return fmpz_mat([h.tolist()[i] for i in range(d)])


def product_rank(generators):
    return len(set(zip(*[(0, *g) for g in generators])))


class Intersection:
    """Two full-rank row lattices in log coordinates modulo order."""

    def __init__(self, left, right, order):
        d = left.nrows()
        h, t = fmpz_mat(left.tolist() + (-right).tolist()).hnf(transform=True)
        # The top HNF rows generate the sum. The bottom transform rows
        # are an integral kernel basis and map onto the lattice intersection.
        self.sum_basis = [[int(h[i, j]) for j in range(d)] for i in range(d)]
        left_coeff = fmpz_mat([row[:d] for row in t.tolist()])
        images = (left_coeff * left).tolist()
        self.particular = [[int(x) for x in row] for row in images[:d]]
        self.steps = [tuple(int(x) % order for x in row) for row in images[d:]]
        det_sum = prod(self.sum_basis[i][i] for i in range(d))
        self.size = order**d * det_sum // int(left.det() * right.det())
        self.rank = product_rank(self.steps)
        self.order = order

    def witness(self, a, b):
        d = len(a)
        rem = [y - x for x, y in zip(a, b)]
        coeff = []
        for j in range(d):
            q, r = divmod(rem[j], self.sum_basis[j][j])
            if r:
                return None
            coeff.append(q)
            for k in range(j, d):
                rem[k] -= q * self.sum_basis[j][k]
        return tuple(
            (v + sum(q * row[j] for q, row in zip(coeff, self.particular))) % self.order
            for j, v in enumerate(a)
        )

    def signatures(self, start):
        seen = {start}
        todo = [start]
        while todo:
            h = todo.pop()
            for step in self.steps:
                nxt = tuple((a + b) % self.order for a, b in zip(h, step))
                if nxt not in seen:
                    seen.add(nxt)
                    todo.append(nxt)
        assert len(seen) == self.size
        return seen


def lift(sig, roots, base, p, omega, B, digits):
    """Invert one parity DFT and enumerate a single bounded quartic pivot."""
    values = [1] + [pow(base, u, p) for u in sig]
    m = len(roots)
    row = [
        sum(v * pow(r, -j, p) for r, v in zip(roots, values)) * pow(m, -1, p) % p
        for j in range(m)
    ]
    pivot = next(x for x in row if x)
    row = [x * pow(pivot, -1, p) % p for x in row]
    ans = set()
    for t in digits:
        if not t:
            continue
        blocks = [digits.get(v * t % p) for v in row]
        if any(v is None for v in blocks):
            continue
        f = tuple(x for pos in zip(*blocks) for x in pos)
        if 0 < energy(f) <= B and evaluate(f, omega, p) == 0:
            ans.add(f)
    return ans


def search(n, p, omega, B, *, cap=8, delta=0.99, augment=False):
    assert p > 16 * B * B and pow(omega, n, p) == p - 1
    base, logs = logarithms(p)
    order = p - 1
    m = n // 4
    rows = reduce_rows(native_basis(n, p, omega), delta)
    hits = []
    stats = Counter(log_table_entries=p, bare_profile_hits=0)
    for ci, cycle in enumerate(root_cycles(n, p, omega, 5)):
        for si in (0, 1):
            roots = cycle[si::2]
            seeds = []
            for i, a in enumerate(rows):
                if energy(a) <= B:
                    continue
                vals = profile([evaluate(a, r, p) for r in roots], logs, order)
                if vals is not None:
                    seeds.append((i, vals))
            if len(seeds) < 2:
                continue
            nu = pow(roots[0], m, p)
            digits = {evaluate(v, nu, p): v for v, _ in ball(4, B)}
            assert len(digits) == sum(1 for _ in ball(4, B))
            for _, origin in seeds:
                stats["bare_profile_tests"] += 1
                if lift(origin, roots, base, p, omega, B, digits):
                    stats["bare_profile_hits"] += 1
            generators = []
            for j in range(1, n // 2 + 1):
                for s in (1, -1):
                    v = profile(
                        [(1 + s * pow(r, j, p)) % p for r in roots], logs, order
                    )
                    if v is not None:
                        generators.append(((j, s), v))
            homes = []
            menus = [(i,) for i in range(len(generators))]
            if augment:
                menus.extend((i, j) for i in (0, 1) for j in range(2, len(generators)))
            for menu in menus:
                gs = [generators[i][1] for i in menu]
                if product_rank(gs) != m:
                    continue
                h = lattice(gs, order)
                if all(h != x[1] for x in homes):
                    homes.append((tuple(generators[i][0] for i in menu), h))
            cache = {}
            for j, (menu1, A) in enumerate(homes):
                for menu2, Bmat in homes[j + 1 :]:
                    join = Intersection(A, Bmat, order)
                    stats["subgroup_pairs"] += 1
                    if join.size > cap:
                        continue
                    for idx, a in seeds:
                        for idy, b in seeds:
                            if idx == idy:
                                continue
                            stats["affine_tests"] += 1
                            c = join.witness(a, b)
                            if c is None:
                                continue
                            stats["nonempty"] += 1
                            for u in join.signatures(c):
                                if u not in cache:
                                    cache[u] = lift(u, roots, base, p, omega, B, digits)
                                for f in cache[u]:
                                    hits.append(
                                        (
                                            ci,
                                            si,
                                            idx,
                                            menu1,
                                            idy,
                                            menu2,
                                            join.size,
                                            join.rank,
                                            f,
                                        )
                                    )
            stats["priced_signatures"] += len(cache)
    return hits, stats


def log_certificate(seed, menu, signature, roots, logs, order):
    """Return exponents witnessing the given signature, by a separate HNF solve."""
    origin = profile([evaluate(seed, r, order + 1) for r in roots], logs, order)
    vectors = [
        profile(
            [(1 + s * pow(r, j, order + 1)) % (order + 1) for r in roots], logs, order
        )
        for j, s in menu
    ]
    d = len(origin)
    matrix = fmpz_mat(
        vectors + [tuple(order * int(i == j) for i in range(d)) for j in range(d)]
    )
    h, t = matrix.hnf(transform=True)
    rem = [x - y for x, y in zip(signature, origin)]
    coeff = []
    for i in range(d):
        quotient, remainder = divmod(rem[i], int(h[i, i]))
        assert not remainder
        coeff.append(quotient)
        for j in range(i, d):
            rem[j] -= quotient * int(h[i, j])
    exponents = tuple(
        sum(coeff[i] * int(t[i, j]) for i in range(d)) % order for j in range(len(menu))
    )
    assert all(
        (origin[i] + sum(e * g[i] for e, g in zip(exponents, vectors))) % order
        == signature[i]
        for i in range(d)
    )
    size = order**d // prod(int(h[i, i]) for i in range(d))
    # Where only one multiplier acts, its least absolute exponent in this
    # coordinate is a lower bound for every joint solution.
    bounds = [0] * len(menu)
    for i, vector in enumerate(vectors):
        for j, coefficient in enumerate(vector):
            if coefficient and all(v[j] == 0 for k, v in enumerate(vectors) if k != i):
                period = order // gcd(order, coefficient)
                residue = exponents[i] % period
                bounds[i] = max(bounds[i], min(residue, period - residue))
    return exponents, size, product_rank(vectors), tuple(bounds)


def replay():
    # Both caps depend only on the declared native LLL basis. The positive
    # fixture was selected by scanning split primes and roots for LLL misses.
    for p, omega, augment, should_reach_minimum in [
        (47809, 21588, True, True),
        (99713, 43978, False, False),
    ]:
        n = 16
        delta = 0.99
        rows = reduce_rows(native_basis(n, p, omega), delta)
        B = min(map(energy, rows)) - 1
        hits, stats = search(n, p, omega, B, augment=augment, delta=delta)
        output = {hit[-1] for hit in hits}
        best_output = min(map(energy, output))
        # The original energy and syndrome ball is joined only after acquisition.
        reference = direct_ball(n, p, omega, B)
        assert output and output <= reference
        optimum = min(map(energy, reference))
        winning = {f for f in output if energy(f) == optimum}
        assert bool(winning) == should_reach_minimum
        print(
            "input",
            (n, p, omega),
            "LLL minimum row",
            B + 1,
            "cap",
            B,
            "two-generator charts",
            augment,
        )
        print(
            "charged search",
            dict(stats),
            "verified outputs",
            len(output),
            "best",
            min(map(energy, output)),
            "minimum",
            optimum,
            "minimum words recovered",
            len(winning),
        )
        if not should_reach_minimum:
            continue
        ci, si, i, left, j, right, count, rank, f = next(
            hit for hit in hits if energy(hit[-1]) == best_output
        )
        roots = root_cycles(n, p, omega, 5)[ci][si::2]
        assert i != j and energy(rows[i]) > B and energy(rows[j]) > B
        _, logs = logarithms(p)
        sig = profile([evaluate(f, r, p) for r in roots], logs, p - 1)
        assert sig is not None
        witnesses = [
            log_certificate(rows[index], menu, sig, roots, logs, p - 1)
            for index, menu in [(i, left), (j, right)]
        ]
        assert all(d == n // 4 for _, _, d, _ in witnesses) and count == rank == 1
        print(
            "orbit",
            (ci, si),
            "seeds",
            (i, j),
            "menus",
            (left, right),
            "intersection size",
            count,
        )
        print(
            "verified (exponents, subgroup size, linear rank, absolute exponent lower bounds)",
            witnesses,
        )
        print("recovered minimum", f)


def audit_phase_characters():
    """Check every signed monomial of weight at most two on a native prime."""
    n, prime, omega = 128, 4294968833, 3579871529
    assert pow(omega, n, prime) == prime - 1
    roots = [pow(omega, j, prime) for j in range(1, 2 * n, 2)]
    raw = [2 + r for r in roots]
    quotients = [
        (2 + pow(r, 25, prime)) * pow(2 + r, -1, prime) % prime for r in roots
    ]
    # One constant, 2n linear monomials, 2n squares and four signs per
    # distinct coordinate pair. Input arithmetic suffices to compare them.
    expected = 1 + 2 * n * (n + 1)
    for label, values in (("binomial", raw), ("cycle quotient", quotients)):
        for index in (1, 2, 4, 8, 16):
            assert (prime - 1) % index == 0
            generators = [pow(x, index, prime) for x in values]
            signed = generators + [pow(x, -1, prime) for x in generators]
            images = {1, *signed}
            images.update(
                a * b % prime for a, b in combinations_with_replacement(signed, 2)
            )
            assert len(images) == expected
        print(label, expected, "distinct weight-two-or-less characters at all five indices")


if __name__ == "__main__":
    replay()
    audit_phase_characters()
