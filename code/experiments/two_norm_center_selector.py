"""Two-norm acquisition on a selected native prime, without a supplied vector.

Requires python-flint. Default search uses only (16,1889,31), a fixed dyadic
center menu, and all signed six-site corrections. The independent small-shell
certificate and rational norms are computed after the physical search.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from flint import arb, ctx, fmpq, fmpz, fmpz_mat, fmpz_poly


def ev(a, w, p):
    return sum(x * pow(w, i, p) for i, x in enumerate(a)) % p


def rotation(a):
    return (-a[-1],) + a[:-1]


def orbit(a):
    for _ in range(2 * len(a)):
        yield a
        a = rotation(a)


def conj(a):
    return (a[0],) + tuple(-x for x in reversed(a[1:]))


def tau(a):
    return tuple(x if i % 2 == 0 else -x for i, x in enumerate(a))


def mul(a, b):
    n = len(a)
    c = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            k = i + j
            c[k % n] += (-1 if k >= n else 1) * x * y
    return tuple(c)


def mult_rows(a):
    return list(orbit(a))[: len(a)]


def norm(a):
    return abs(int((fmpz_poly([0, 1]) ** len(a) + 1).resultant(fmpz_poly(list(a)))))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def corrections(m, cap):
    for k in range(min(m, cap) + 1):
        for sites in combinations(range(m), k):
            for signs in product((-1, 1), repeat=k):
                a = [0] * m
                for i, s in zip(sites, signs):
                    a[i] = s
                yield tuple(a)


def centers(n, p, w):
    m = n // 2
    theta = w * w % p
    scale = n // 4
    g = 1
    while g <= 4 * n:
        h = [(g * pow(theta, -j, p) + p // 2) % p - p // 2 for j in range(m)]
        c = tuple((2 * scale * x + p) // (2 * p) for x in h)
        if any(c) and ev(c, theta, p):
            yield g, c
        g *= 2


def norm_one_coeffs(G):
    """At most one solution needed. Exact LDL completion of squares at cap 1."""
    n = G.nrows()
    for i in range(n):
        if G[i, i] == 1:
            return tuple(int(k == i) for k in range(n)), 0
    L = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    D = []
    for i in range(n):
        for j in range(i):
            L[i][j] = (
                int(G[i, j]) - sum(L[i][k] * L[j][k] * D[k] for k in range(j))
            ) / D[j]
        D.append(Fraction(int(G[i, i])) - sum(L[i][j] ** 2 * D[j] for j in range(i)))
        assert D[-1] > 0
    x = [0] * n
    nodes = 0

    def visit(i, left):
        nonlocal nodes
        nodes += 1
        if i < 0:
            return tuple(x) if any(x) else None
        shift = sum((L[j][i] * x[j] for j in range(i + 1, n)), Fraction())
        bound = left / D[i]
        radius = isqrt((bound.numerator * shift.denominator**2) // bound.denominator)
        for xi in range(
            -((radius + shift.numerator) // shift.denominator),
            (radius - shift.numerator) // shift.denominator + 1,
        ):
            x[i] = xi
            res = visit(i - 1, left - D[i] * (xi + shift) ** 2)
            if res is not None:
                return res
        return None

    ans = visit(n - 1, Fraction(1))
    return ans, nodes


def integer_square_roots(a, stats):
    """Square roots in Q[zeta] by a separating element and rational factoring.

    Interpolate Norm((T-k*zeta)^2-a) at 2n+1 consecutive integer points.
    A squarefree norm makes T a separating coordinate in the quadratic
    algebra. Each rational factor of degree n yields one K-linear factor.
    """
    from flint import fmpq_poly
    from math import comb

    n = len(a)
    X = fmpz_poly([0, 1])
    cycl = X**n + 1
    D = fmpz_poly(list(a))
    for k in range(1, comb(2 * n, 2) + 2):
        stats["separating_shifts"] += 1
        values = [cycl.resultant((v - k * X) ** 2 - D) for v in range(2 * n + 1)]
        # Newton interpolation at the integers: sum Delta^j F(0) binom(T,j).
        T = fmpq_poly([0, 1])
        basis = fmpq_poly([1])
        F = fmpq_poly()
        for j in range(2 * n + 1):
            F += basis * values[0]
            values = [b - a for a, b in zip(values, values[1:])]
            basis = basis * (T - j) / (j + 1)
        assert F.denom() == 1 and F.degree() == 2 * n
        F = F.numer()
        if F.gcd(F.derivative()).degree() == 0:
            break
    else:
        raise AssertionError("separating shift bound")
    stats["rational_factorizations"] += 1
    c, fac = F.factor()
    assert c == 1 and all(e == 1 for _, e in fac)
    Kmod = fmpq_poly(cycl)
    kx = k * T
    for A, _ in fac:
        if A.degree() != n:
            continue
        # Compute A(Z+k*zeta) mod Z^2-D by Horner in the quadratic algebra.
        r, s = fmpq_poly(), fmpq_poly()
        for d in reversed(A.coeffs()):
            r, s = (kx * r + fmpq_poly(D) * s + d) % Kmod, (r + kx * s) % Kmod
        assert s != 0
        gcd, inv, _ = s.xgcd(Kmod)
        assert gcd == 1
        root = (-r * inv) % Kmod
        if root.denom() == 1:
            coeffs = tuple(int(root[i]) for i in range(n))
            assert mul(coeffs, coeffs) == a
            yield coeffs


class Embeddings:
    def __init__(self, n):
        self.n = n
        self.js = range(1, 2 * n, 2)
        self.c = {
            j: [arb.cos_pi_fmpq(fmpq(j * k, n)) for k in range(n)] for j in self.js
        }
        self.s = {
            j: [arb.sin_pi_fmpq(fmpq(j * k, n)) for k in range(n)] for j in self.js
        }

    def real(self, a):
        return {j: dot(row, a) for j, row in self.c.items()}

    def magnitudes(self, a):
        return {
            j: (dot(self.c[j], a) ** 2 + dot(self.s[j], a) ** 2).sqrt() for j in self.js
        }

    def rounded_trace(self, values):
        out = []
        for i in range(self.n):
            q = sum(values[j] * self.c[j][i] for j in self.js) / self.n
            if not q.rad() < arb(1) / (4 * self.n**2):
                raise ArithmeticError("increase Arb precision")
            if i == 0:
                # The mean deficit is one-sided, including the 1/2 endpoint.
                v = q.union(q + fmpq(1, 2)).unique_fmpz()
            else:
                # max |cos(pi*j*i/n)| <= cos(pi/n) for odd j and 0<i<n.
                v = (q + fmpq(1, 2)).floor().unique_fmpz()
            if v is None:
                return None
            out.append(int(v))
        return tuple(out)

    def lifts(self, u, stats):
        mags = self.magnitudes(u)
        t = self.rounded_trace(mags)
        if t is None or conj(t) != t or tau(t) != t:
            return
        excess = t[0] - sum(mags.values()) / self.n
        h = mul(u, conj(u))
        diff = tuple(x - y for x, y in zip(mul(t, t), h))
        if any(diff):
            images = self.real(diff)
            if any(v < 0 for v in images.values()):
                return
            assert all(v > 0 for v in images.values()), "insufficient precision"
            for r in integer_square_roots(diff, stats):
                if conj(r) != r or tuple(-z for z in tau(r)) != r:
                    continue
                s = tuple(x + y for x, y in zip(t, r))
                if all(v > 0 for v in self.real(s).values()):
                    yield s, excess
        elif all(v > 0 for v in self.real(t).values()):
            yield t, excess


def recover(u, s, p, w, stats):
    stats["exact_gram_trials"] += 1
    n = len(u)
    H = fmpz_mat(mult_rows(u) + mult_rows(s)).hnf()
    J = fmpz_mat([[int(H[i, j]) for j in range(n)] for i in range(n)]).lll(gram="exact")
    S = fmpz_mat(mult_rows(s))
    G = J * S.inv() * J.transpose()
    if any(q.q != 1 for q in G.entries()) or G.det() != 1:
        return
    G = fmpz_mat(n, n, [int(q) for q in G.entries()])
    red, T = G.lll(transform=True, rep="gram", gram="exact")
    assert red == T * G * T.transpose() and abs(T.det()) == 1
    z, nodes = norm_one_coeffs(red)
    stats["norm_one_nodes"] += nodes
    if z is None:
        return
    tmp = fmpz_mat([list(z)]) * T * J
    a = tuple(int(i) for i in tmp.entries())
    assert mul(a, conj(a)) == s
    for f in orbit(a):
        if ev(f, w, p) == 0 and mul(f, tau(f)) == u:
            yield f


def direct_through_five(n, p, w, cap):
    """Independent search of signed unit-root orbits. A digit 2 alone cannot vanish."""
    assert 0 < cap <= 5
    tested = 0
    for e in range(1, cap + 1):
        for doubles in range(e // 4 + 1):
            singles = e - 4 * doubles
            if singles == 0:
                assert doubles == 1 and p > 2
                continue
            for double_pos in combinations(range(1, n), doubles):
                rest = [j for j in range(1, n) if j not in double_pos]
                for one_pos in combinations(rest, singles - 1):
                    for signs in product((-1, 1), repeat=doubles + singles - 1):
                        a = [0] * n
                        a[0] = 1
                        for j, z in zip(double_pos, signs):
                            a[j] = 2 * z
                        for j, z in zip(one_pos, signs[doubles:]):
                            a[j] = z
                        tested += 1
                        if ev(a, w, p) == 0:
                            return e, tested
    return None, tested


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="?", default=16)
    parser.add_argument("p", type=int, nargs="?", default=1889)
    parser.add_argument("omega", type=int, nargs="?", default=31)
    args = parser.parse_args()
    n, p, w = args.n, args.p, args.omega
    assert n >= 4 and n & (n - 1) == 0 and fmpz(p).is_prime() and pow(w, n, p) == p - 1
    ctx.prec = 256
    E = Embeddings(n)
    theta = w * w % p
    menu = list(centers(n, p, w))
    buckets = defaultdict(list)
    for d in corrections(n // 2, n // 4 + 2):
        buckets[ev(d, theta, p)].append(d)
    stats = Counter()
    accepted = []
    for g, c in menu:
        for d in buckets[-ev(c, theta, p) % p]:
            v = tuple(a + b for a, b in zip(c, d))
            if not any(v):
                continue
            stats["lower_candidates"] += 1
            assert ev(v, theta, p) == 0
            u = tuple(v[i // 2] if i % 2 == 0 else 0 for i in range(n))
            for s, excess in E.lifts(u, stats):
                for f in recover(u, s, p, w, stats):
                    accepted.append((dot(f, f), g, f, c, d, v, s, excess))
    print(
        "inputs",
        n,
        p,
        w,
        "centers",
        [(g, ev(c, theta, p)) for g, c in menu],
        "joined_corrections",
        sum(map(len, buckets.values())),
    )
    print("work", dict(stats), "verified_physical_hits", len(accepted))
    if not accepted:
        print("INCONCLUSIVE")
        return
    e, g, f, c, d, v, s, excess = min(accepted, key=lambda row: row[:3])
    print(
        "selected_energy", e, "g", g, "center", c, "correction", d, "relative_norm", v
    )
    print("word", f, "s", s, "flatness_excess", excess.str(20))
    assert norm(f) == norm(v) and norm(f) % p == 0 and dot(f, f) == s[0]
    source_norms = [norm(a) for _, a in menu]
    print(
        "selected_norm",
        norm(f),
        "foreign_factors",
        fmpz(norm(f) // p).factor(),
        "all_center_norms",
        source_norms,
        "cofactor_gcd_by_center",
        [gcd(z, norm(f) // p) for z in source_norms],
    )
    if e <= 5:
        truth, tested = direct_through_five(n, p, w, e)
        print(
            "held_out_independent_minimum", truth, "signed_pinned_words_checked", tested
        )
        assert truth == e
    if (n, p, w) == (16, 1889, 31):
        assert e == 5 and g == 8 and norm(f) // p % 97 == 0
        assert all(z % 97 for z in source_norms) and 0 < excess and excess < arb(1) / 2


if __name__ == "__main__":
    main()
