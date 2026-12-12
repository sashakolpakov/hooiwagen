"""Certify a conductor cut and solve its original affine sections. Requires python-flint."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import ceil, floor, isqrt, prod

from flint import acb, arb, ctx, fmpq_mat, fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def times_x(word):
    return [-word[-1], *word[:-1]]


def matrix_rows(matrix):
    return [list(map(int, row)) for row in matrix.tolist()]


def complement_basis(n, p, omega, d):
    """Integer kernel of the other d-1 evaluations above omega**d."""
    roots = [pow(omega, 1 + 2 * (n // d) * i, p) for i in range(1, d)]
    rows = [[pow(r, j, p) for j in range(n)] for r in roots]
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[pivot], rows[j] = rows[j], rows[pivot]
        rows[j] = [x * pow(rows[j][j], -1, p) % p for x in rows[j]]
        for i in range(len(rows)):
            if i != j:
                rows[i] = [(x - rows[i][j] * a) % p for x, a in zip(rows[i], rows[j])]
    basis = [
        [int(i == j) * (p if j < len(rows) else 1) for j in range(n)] for i in range(n)
    ]
    for i in range(len(rows), n):
        for j, row in enumerate(rows):
            basis[i][j] = -row[i] % p
    assert abs(fmpz_mat(basis).det()) == p ** (d - 1)
    reduced = reduce_rows(basis, 0.99)
    assert all(evaluate(g, r, p) == 0 for g in reduced for r in roots)
    return reduced


def field_values(word):
    h = len(word)
    values = []
    for j in range(1, 2 * h, 2):
        root = (acb(j) / h).exp_pi_i()
        z = acb(0)
        for c in reversed(word):
            z = z * root + c
        values.append(z)
    return values


def content_index(g, d):
    # Coefficients of G in the X^j basis differ from U_l by O_F-units.
    cols = []
    for j in range(d):
        u = g[j::d]
        for _ in u:
            cols.append(u)
            u = times_x(u)
    m = len(g) // d
    return abs(int(fmpz_mat(matrix_rows(fmpz_mat(cols).hnf())[:m]).det()))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


class AffineBall:
    """Exact shifted enumeration with one reusable rational Gram-Schmidt frame."""

    def __init__(self, rows):
        self.rows = reduce_rows(rows, 0.99)
        self.orth = []
        self.norm = []
        self.coeff = []
        for v in self.rows:
            t = [Fraction(dot(v, u), s) for u, s in zip(self.orth, self.norm)]
            y = (
                [a - dot(t, col) for a, col in zip(v, zip(*self.orth))]
                if t
                else list(v)
            )
            self.orth.append(y)
            self.norm.append(dot(y, y))
            self.coeff.append(t)
        self.nodes = 0

    def points(self, shift, bound):
        t = [Fraction(dot(shift, v), s) for v, s in zip(self.orth, self.norm)]
        remaining = bound - energy(shift) + sum(z * z * s for z, s in zip(t, self.norm))
        coeff = [0] * len(self.rows)

        def visit(j, room):
            self.nodes += 1
            if room < 0:
                return
            if j < 0:
                yield tuple(
                    a + dot(coeff, col) for a, col in zip(shift, zip(*self.rows))
                )
                return
            center = -t[j] - sum(
                coeff[i] * self.coeff[i][j] for i in range(j + 1, len(coeff))
            )
            r = isqrt(ceil(room / self.norm[j])) + 1
            for k in range(floor(center) - r, ceil(center) + r + 1):
                new_room = room - self.norm[j] * (k - center) ** 2
                if new_room >= 0:
                    coeff[j] = k
                    yield from visit(j - 1, new_room)

        yield from visit(len(coeff) - 1, remaining)


def projected_words(g, d):
    # slot zero of X^k G f is c_k. Build all physical linear maps by rotations.
    n = len(g)
    powers = [g]
    for _ in range(n + d - 2):
        powers.append(times_x(powers[-1]))
    return [[powers[i + k][::d] for i in range(n)] for k in range(d)]


class Slice:
    def __init__(self, rows):
        A = fmpz_mat(rows)
        H, T = A.hnf(transform=True)
        m = A.ncols()
        H, T = matrix_rows(H), matrix_rows(T)
        assert not any(any(r) for r in H[m:])
        self.inverse = fmpz_mat(H[:m]).inv()
        self.section = T[:m]
        self.ball = AffineBall(T[m:])

    def points(self, key, budget):
        z = (fmpq_mat([list(key)]) * self.inverse).tolist()[0]
        if any(a.denominator != 1 for a in z):
            return
        shift = [dot(map(int, z), col) for col in zip(*self.section)]
        yield from self.ball.points(shift, budget)


def nonbinomial(d, row_index, slack):
    n, p, omega = 16, 577, 33
    m = n // d
    native = native_basis(n, p, omega)
    bound = min(map(energy, reduce_rows(native, 0.99))) + slack
    g = complement_basis(n, p, omega, d)[row_index]
    assert evaluate(g, omega, p) and content_index(g, d) == 1
    mods = [abs(z) ** 2 for z in field_values(g)]
    Msq = [reduce(arb.max, mods[j::m]) for j in range(m)]
    norm_price = bound * arb(prod(Msq)).root(m) / arb(p * p).root(m)
    assert norm_price > d

    outer_bound = int((bound * reduce(arb.max, Msq) / d).upper().ceil().unique_fmpz())
    output_ball = AffineBall(native_basis(m, p, pow(omega, d, p)))
    keys = []
    outer_count = 0
    for key in output_ball.points([0] * m, outer_bound):
        outer_count += 1
        weighted = sum(abs(v) ** 2 / M for v, M in zip(field_values(key), Msq))
        if d * weighted < m * bound:
            keys.append(key)
        else:
            assert d * weighted > m * bound, (
                "increase precision or resolve equality exactly"
            )

    maps = projected_words(g, d)
    branches = [Slice(rows) for rows in maps]
    recovered = set()
    hit_branches = 0
    for branch in branches:
        for key in keys:
            out = set(branch.points(key, bound))
            assert all(energy(f) <= bound and evaluate(f, omega, p) == 0 for f in out)
            hit_branches += bool(out)
            recovered.update(out)
    # Independent native enumeration runs after each original affine section.
    original = set(AffineBall(native).points([0] * n, bound))
    assert recovered == original
    hist = Counter(energy(f) for f in recovered)
    mu = min(e for e in hist if e)
    full = sum(
        all(any(dot(f, col) for col in zip(*A)) for A in maps)
        for f in recovered
        if energy(f) == mu
    )
    assert (outer_count, len(keys), full) == ({4: (25, 1, 0), 2: (2273, 369, 96)}[d])
    if d == 2:
        assert bound**n >= d**n * p**2
    print(
        {
            "d": d,
            "cap": bound,
            "donor_index": row_index,
            "donor": g,
            "norm_price": round(float(norm_price), 6),
            "outer_candidates": outer_count,
            "output_labels": len(keys),
            "sections": d * len(keys),
            "occupied_sections": hit_branches,
            "section_nodes": sum(b.ball.nodes for b in branches),
            "full_output_minima": full,
            "original_shell_counts": dict(sorted(hist.items())),
        }
    )


def binomial():
    n, d, a = 32, 4, 30
    p = a**n + 1
    assert fmpz(p).is_prime() and pow(a, n, p) == p - 1
    g = [0] * n
    g[0] = 1
    for j in range(1, d):
        g[n - j] = -(a**j)
    f = [a, -1] + [0] * (n - 2)
    assert content_index(g, d) == 1 and evaluate(f, a, p) == 0
    maps = projected_words(g, d)
    for _ in range(2 * n):
        assert sum(any(dot(f, col) for col in zip(*A)) for A in maps) == 1
        f = times_x(f)
    print(
        {
            "n": n,
            "a": a,
            "cap": a * a + 1,
            "support_bound": str(Fraction(a * a + 1, (a - 1) ** 2)),
            "checked_signed_rotations": 2 * n,
        }
    )


def overflow():
    """A higher-cap stress test of stopping before every output class is listed."""
    n, p, omega, d = 16, 577, 33, 8
    m = n // d
    native = fmpz_mat(native_basis(n, p, omega))
    bound = 2 * min(map(energy, reduce_rows(matrix_rows(native), 0.99)))
    g = complement_basis(n, p, omega, d)[0]
    assert evaluate(g, omega, p) and content_index(g, d) == 1
    group = [abs(z) ** 2 for z in field_values(g)]
    Msq = [reduce(arb.max, group[j::m]) for j in range(m)]
    ratios = [Msq[j] * sum(1 / t for t in group[j::m]) / d for j in range(m)]
    assert reduce(arb.max, ratios) < arb(d) / 2
    powers = [g]
    for _ in range(n - 1):
        powers.append(times_x(powers[-1]))
    image = native * fmpz_mat(powers)
    residue_map = image.inv()
    index = abs(int(image.det())) // p**d
    outer = int((bound * reduce(arb.max, Msq) / d).upper().ceil().unique_fmpz())
    lower = AffineBall(native_basis(m, p, pow(omega, d, p)))
    buckets = {}
    tested = accepted = pairs = 0
    for key in lower.points([0] * m, outer):
        tested += 1
        score = sum(abs(v) ** 2 / M for v, M in zip(field_values(key), Msq)) * d
        if score > m * bound:
            continue
        assert score < m * bound
        accepted += 1
        axis = [key[i // d] if i % d == 0 else 0 for i in range(n)]
        lifted = (fmpq_mat([axis]) * residue_map).tolist()[0]
        whole = tuple(int(x.numerator) // int(x.denominator) for x in lifted)
        residue = tuple(x - z for x, z in zip(lifted, whole))
        bucket = buckets.setdefault(residue, [])
        bucket.append(whole)
        if len(bucket) <= m + 1:
            continue
        for i, u in enumerate(bucket):
            for v in bucket[:i]:
                pairs += 1
                coordinates = [x - y for x, y in zip(u, v)]
                f = matrix_rows(fmpz_mat([coordinates]) * native)[0]
                if any(f) and energy(f) <= bound:
                    assert evaluate(f, omega, p) == 0
                    print(
                        {
                            "d": d,
                            "overflow_cap": bound,
                            "distortion": round(float(max(ratios)), 6),
                            "quotient_index": index,
                            "lower_candidates_tested": tested,
                            "affordable_labels_read": accepted,
                            "buckets_seen": len(buckets),
                            "pairs_tested": pairs,
                            "original_energy": energy(f),
                            "word": f,
                        }
                    )
                    return
        raise AssertionError(
            "negative inner products cannot hold on m+2 distinct points"
        )
    raise AssertionError("expected an occupied bucket with m+2 elements")


def multipliers():
    """Find every strict-budget multiplier up to a signed rotation, with repetitions."""
    n, p, omega, d = 16, 47809, 21588, 8
    m = n // d
    g = complement_basis(n, p, omega, d)[5]
    assert evaluate(g, omega, p) and content_index(g, d) == 1
    powers = []
    v = g
    for _ in range(n):
        powers.append(v)
        v = times_x(v)
    index = abs(int(fmpz_mat(powers).det())) // p ** (d - 1)
    assert index == 97
    spectral = [abs(z) ** 2 for z in field_values(g)]
    Msq = [reduce(arb.max, spectral[j::m]) for j in range(m)]
    ratios = [Msq[i % m] / v for i, v in enumerate(spectral)]
    assert any(r > 1 for r in ratios)
    roots = [(acb(i) / n).exp_pi_i() for i in range(1, 2 * n, 2)]
    basis = [[z**j for j in range(n)] for z in roots]

    def distortion(mark):
        value = [
            r * abs(sum(s * row[j] for j, s in mark)) ** 2
            for r, row in zip(ratios, basis)
        ]
        return reduce(arb.max, [sum(value[j::m]) / d for j in range(m)])

    trials = 0
    passing = []
    for weight in range(1, d // 2):
        for sites in combinations(range(1, n), weight - 1):
            for signs in product((-1, 1), repeat=weight - 1):
                mark = ((0, 1), *zip(sites, signs))
                trials += 1
                kappa = distortion(mark)
                if kappa < d // 2:
                    passing.append(mark)
                else:
                    assert kappa > d // 2
    found = ((0, 1), (5, 1))
    assert found in passing and trials == 451 and len(passing) == 2
    # Check whether the acquired width bound meets any colliding labels on this cap.
    image = fmpz_mat(native_basis(n, p, omega)) * fmpz_mat(powers)
    residue_map = image.inv()
    cap = 8
    outer = int((cap * reduce(arb.max, Msq) / d).upper().ceil().unique_fmpz())
    lower = AffineBall(native_basis(m, p, pow(omega, d, p)))
    occupied = Counter()
    for c in lower.points([0] * m, outer):
        cost = sum(abs(z) ** 2 / M for z, M in zip(field_values(c), Msq)) * d
        if cost > m * cap:
            continue
        assert cost < m * cap
        axis = [c[i // d] if i % d == 0 else 0 for i in range(n)]
        z = (fmpq_mat([axis]) * residue_map).tolist()[0]
        key = tuple(v - int(v.numerator) // int(v.denominator) for v in z)
        occupied[key] += 1
    assert sorted(occupied.values()) == [1] * 5
    print(
        {
            "n": n,
            "p": p,
            "d": d,
            "complementary_donor": g,
            "index": index,
            "cap8_keys": len(occupied),
            "multiplier_trials": trials,
            "passing": len(passing),
            "ordinary_distortion": round(float(distortion(((0, 1),))), 6),
            "binomial_distortion": round(float(distortion(found)), 6),
        }
    )


if __name__ == "__main__":
    ctx.prec = 160
    binomial()
    nonbinomial(d=4, row_index=0, slack=0)
    nonbinomial(d=2, row_index=3, slack=1)
    overflow()
    multipliers()
