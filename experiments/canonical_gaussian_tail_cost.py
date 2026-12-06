"""Scratch exact Gaussian suffix pricing on true native grade sources."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt

from folded_anchor_windows import energy, gram_schmidt, native_basis, reduce_rows
from native_pair_orbit_alias import galois


def mul(h, z):
    a, b = h
    x, y = z
    return a * x - b * y, b * x + a * y


def cd(a, b):
    return -((-a) // b)


def nint(a, b):
    return (2 * a + b) // (2 * b)


def gauss(p, w):
    x, y = (p, 0), (w, 1)
    while True:
        if energy(y) < energy(x):
            x, y = y, x
        c = nint(sum(a * b for a, b in zip(x, y)), energy(x))
        if not c:
            return x, y
        y = tuple(v - c * u for u, v in zip(x, y))


def acquire(n, p, w):
    candidates = []
    for u in range(1, 2 * n, 2):
        x, y = gauss(p, pow(w, u, p))
        for c, d in product((-1, 0, 1), repeat=2):
            a, b = tuple(c * v + d * z for v, z in zip(x, y))
            if not a or not b or b % p == 0:
                continue
            e = (u + n if a * b < 0 else u) % (2 * n)
            a, b = abs(a), abs(b)
            if a == b:
                continue
            if a < b:
                a, b, e = b, a, -e % (2 * n)
            g = gcd(a, b)
            a, b = a // g, b // g
            assert a * pow(b, -1, p) % p == pow(w, e, p)
            candidates.append((a, b, e))
    return min(candidates)


def raw_representative(s, m, a, b):
    r = []
    for j in range(m - 1):
        w = b ** (m - 1 - j)
        v = tuple(x * pow(w, -1, a) % a for x in s)
        assert all((x - w * y) % a == 0 for x, y in zip(s, v))
        s = tuple((x - w * y) // a for x, y in zip(s, v))
        r.append(v)
    return [*r, s]


def packet_marks(site, x, y, L):
    a = x * x if site == 0 else 1
    b = a * (x if site == 2 else y if site == 3 else 1)
    return a, b


def open_lifts(s, m, a, b, D, start, L):
    r = raw_representative(s, m, a, b)
    scale = a * a - b * b
    A = {((0, 0), 0): (1, 1, 1)}
    denom = 1
    center = (0, 0)
    states = 0
    for j in range(m):
        states += len(A)
        N = {}
        if j + 1 == m:
            poles = ((0, 0),)
        else:
            center = tuple(b * x - denom * y for x, y in zip(center, r[j]))
            denom *= a
            distance = isqrt(D * denom**2 // scale)
            intervals = (
                range(cd(x - distance, denom), (x + distance) // denom + 1)
                for x in center
            )
            poles = tuple(
                t
                for t in product(*intervals)
                if energy(tuple(denom * x - y for x, y in zip(t, center))) * scale
                <= D * denom**2
            )
        for (prior, E), (cnt, mass, probe) in A.items():
            for h in poles:
                digit = tuple(x + a * y - b * z for x, y, z in zip(r[j], h, prior))
                e = E + energy(digit)
                if e > D:
                    continue
                k = h, e
                old, om, op = N.get(k, (0, 0, 0))
                u, v = packet_marks(start + j, *digit, L)
                N[k] = old + cnt, om + mass * u, op + probe * v
        A = N
    return {e: cm for (_, e), cm in A.items()}, states


class Chart:
    def __init__(self, n, p, w, cap):
        self.n, self.period, self.p, self.cap = n, n // 2, p, cap
        self.a, self.b, self.stride = acquire(n, p, w)
        self.root = pow(w, self.stride, p)
        self.rho = pow(self.root, self.period, p)
        self.H = tuple(reduce_rows(native_basis(2, p, self.rho), 0.99)[0])
        assert energy(self.H) == p and (self.H[0] + self.H[1] * self.rho) % p == 0
        self.invH = (self.H[0], -self.H[1])
        self.inv = pow(self.a, -1, p)
        self.pwr = [pow(self.b, m, p) for m in range(self.period + 1)]
        self.kernel = [
            (self.a ** (2 * m) - self.b ** (2 * m))
            // (self.a * self.a - self.b * self.b)
            for m in range(self.period + 1)
        ]
        s = isqrt(cap)
        self.pool = tuple(
            (x, y, x * x + y * y, (x + self.rho * y) % p)
            for x, y in product(range(-s, s + 1), repeat=2)
            if x * x + y * y <= cap
        )
        self.nearest = cache(self.build_nearest)

    def build_nearest(self, z):
        ab = mul(self.invH, (z, 0))
        v = tuple(nint(-x, self.p) for x in ab)
        a, b = mul(self.H, v)
        return energy((a + z, b))

    def targets(self, z, R):
        ab = mul(self.invH, (z, 0))
        radius = isqrt(R * self.p)
        I = (range(cd(-x - radius, self.p), (-x + radius) // self.p + 1) for x in ab)
        for u in product(*I):
            a, b = mul(self.H, u)
            if energy((a + z, b)) <= R:
                yield a + z, b

    def run(self, branch):
        stats = Counter()
        A = {(0, 0): (1, 1, 1)}
        out = {}

        def add(E, cnt, mass, probe):
            oc, om, op = out.get(E, (0, 0, 0))
            out[E] = oc + cnt, om + mass, op + probe

        for j in range(self.period):
            N = {}
            m = self.period - j
            for (state, E), (cnt, mass, probe) in A.items():
                stats["visited"] += 1
                D = self.cap - E
                R = D * self.kernel[m]
                z = (-self.pwr[m] * state) % self.p
                if branch != "plain" and self.nearest(z) > R:
                    stats["rejected"] += 1
                    continue
                if branch == "hybrid" and R <= 2 * self.p:
                    stats["suffix_calls"] += 1
                    for S in self.targets(z, R):
                        stats["raw_lifts"] += 1
                        prices, outer = open_lifts(
                            S, m, self.a, self.b, D, j, self.period
                        )
                        stats["open_states"] += outer
                        for e, (q, qm, qf) in prices.items():
                            add(E + e, cnt * q, mass * qm, probe * qf)
                    continue
                stats["expanded"] += 1
                for x, y, e, v in self.pool:
                    if e > D:
                        continue
                    h = self.inv * (self.b * state + v) % self.p
                    k = h, E + e
                    pc, pm, pf = N.get(k, (0, 0, 0))
                    u, t = packet_marks(j, x, y, self.period)
                    N[k] = pc + cnt, pm + mass * u, pf + probe * t
                    stats["steps"] += 1
            A = N
        for (state, E), (cnt, mass, probe) in A.items():
            if state == 0:
                add(E, cnt, mass, probe)
        return out, stats


def audit(rows, n, stride, cap):
    cov, proj = gram_schmidt(rows)
    counts = {}
    nodes = 0

    def visit(suffix, remaining):
        nonlocal nodes
        nodes += 1
        j = n - len(suffix) - 1
        if j < 0:
            f = tuple(sum(a * b for a, b in zip(suffix, col)) for col in zip(*rows))
            f = galois(f, pow(stride, -1, 2 * n))
            e = energy(f)
            assert e == cap - remaining
            v = counts.get(e, (0, 0, 0))
            values = 1, f[0] ** 2, f[0] ** 2 * f[2] * f[n // 2 + 3]
            counts[e] = tuple(x + y for x, y in zip(v, values))
            return
        t = sum((u * proj[i][j] for i, u in enumerate(suffix, j + 1)), Fraction(0))
        d = t.denominator
        r = remaining * d * d / cov[j]
        q = isqrt(r.numerator // r.denominator)
        for k in range(cd(-q - t.numerator, d), (q - t.numerator) // d + 1):
            visit((k, *suffix), remaining - cov[j] * (k + t) ** 2)

    visit((), Fraction(cap))
    return counts, nodes


def main():
    for n, p, w in ((16, 641, 160), (8, 1777, 446), (16, 3041, 1522), (16, 4801, 3602)):
        native = reduce_rows(native_basis(n, p, w), 0.99)
        cap = min(map(energy, native))
        c = Chart(n, p, w, cap)
        print("chart", n, p, w, (c.a, c.b, c.stride), c.H, "cap", cap, flush=True)
        previous = None
        for name in ("plain", "pruned", "hybrid"):
            values, stats = c.run(name)
            print(name, values, dict(stats), flush=True)
            if previous is not None:
                assert values == previous
            previous = values
        independent, nodes = audit(native, n, c.stride, cap)
        assert independent == values
        print("independent full audit", nodes, flush=True)


if __name__ == "__main__":
    main()
