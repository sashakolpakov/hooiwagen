"""Exact count, robust period recovery and witness join on composite cyclic groups.

A term (w,r,d) on C_N has value w where x = r mod d, with d dividing N.
The high-order replay uses gcd, CRT and interval counts, never an N-entry array.
"""

from collections import Counter
from math import gcd, lcm
from random import Random


def intersect(first, second):
    a, m = first
    b, n = second
    g = gcd(m, n)
    if (b - a) % g:
        return None
    n1 = n // g
    k = ((b - a) // g * pow(m // g, -1, n1)) % n1 if n1 > 1 else 0
    return (a + m * k) % (m * n1), m * n1


def interval_size(flat, lo, hi):
    r, d = flat
    return (hi - r) // d - (lo - 1 - r) // d


class Table:
    def __init__(self, N, terms):
        self.N = N
        self.terms = Counter()
        for weight, r, d in terms:
            if d < 1 or N % d:
                raise ValueError("invalid cyclic flat modulus")
            self.terms[r % d, d] += weight
        self.terms = {c: w for c, w in self.terms.items() if w}
        self.bound = sum(map(abs, self.terms.values()))

    def value(self, x):
        return sum(w for (r, d), w in self.terms.items() if x % d == r)

    def measure(self, lo, hi, allow=(0, 1)):
        return sum(
            w * interval_size(hit, lo, hi)
            for flat, w in self.terms.items()
            if (hit := intersect(flat, allow)) is not None
        )

    def multiply(self, other):
        assert self.N == other.N
        return Table(
            self.N,
            [
                (v * w, *hit)
                for flat, v in self.terms.items()
                for alt, w in other.terms.items()
                if (hit := intersect(flat, alt)) is not None
            ],
        )

    def difference(self, shift):
        return Table(
            self.N,
            [(w, r - shift, d) for (r, d), w in self.terms.items()]
            + [(-w, r, d) for (r, d), w in self.terms.items()],
        )

    def project(self, D):
        """Push convolution counts along C_N -> C_D."""
        assert self.N % D == 0
        out = []
        for (r, d), w in self.terms.items():
            g = gcd(d, D)
            out.append((w * (self.N // lcm(d, D)), r, g))
        return Table(D, out)


class Support:
    def __init__(self, table, work):
        self.table, self.work = table, work
        self.squares = table.multiply(table)

    def scan(self, cap, allow=(0, 1), avoid=None, erased=()):
        """Return the support up to cap, or None; all slice tests are exact."""
        removed = [
            (x, self.table.value(x) ** 2)
            for x in erased
            if x % allow[1] == allow[0] and (avoid is None or x % avoid[1] != avoid[0])
        ]
        excluded = None if avoid is None else intersect(allow, avoid)

        def mass(lo, hi):
            self.work["squared slice prices"] += 1
            result = self.squares.measure(lo, hi, allow)
            if excluded is not None:
                result -= self.squares.measure(lo, hi, excluded)
            result -= sum(w for x, w in removed if lo <= x <= hi)
            assert result >= 0
            return result

        if mass(0, self.table.N - 1) > cap * self.table.bound**2:
            return None
        hits = []
        stack = [(0, self.table.N - 1)]
        while stack:
            lo, hi = stack.pop()
            if not mass(lo, hi):
                continue
            if lo == hi:
                hits.append(lo)
                if len(hits) > cap:
                    return None
            else:
                mid = (lo + hi) // 2
                stack.extend(((mid + 1, hi), (lo, mid)))
        return hits

    def first(self, avoid=None, erased=()):
        # Binary interval descent also works after subtracting a subgroup coset.
        N = self.table.N
        removed = [
            (x, self.table.value(x) ** 2)
            for x in erased
            if avoid is None or x % avoid[1] != avoid[0]
        ]

        def mass(lo, hi):
            self.work["squared slice prices"] += 1
            return (
                self.squares.measure(lo, hi)
                - (self.squares.measure(lo, hi, avoid) if avoid else 0)
                - sum(w for x, w in removed if lo <= x <= hi)
            )

        if not mass(0, N - 1):
            return None
        return select_first(N, mass)


def select_first(N, mass):
    lo, hi = 0, N - 1
    assert mass(lo, hi) > 0
    while lo < hi:
        mid = (lo + hi) // 2
        if mass(lo, mid) > 0:
            hi = mid
        else:
            lo = mid + 1
    return lo


def recover(table, K, C):
    N = table.N
    work = Counter()
    original = Support(table, work)
    levels = (N - 1).bit_length()
    small = original.scan(4 * (K + 1) * (levels + 1) * C + K)
    if small is not None:
        return Table(N, [(table.value(x), x, N) for x in small]), {"sparse": len(small)}, work
    erased = set()
    hull_steps = []
    for _ in range(K + 1):
        anchor = original.first(erased=erased)
        if anchor is None:
            return None, {}, work
        frame = [anchor]
        step = N
        while (x := original.first((anchor % step, step), erased)) is not None:
            step = gcd(step, x - anchor)
            frame.append(x)
        hull_steps.append(step)
        erased.update(frame)
    carrier = (anchor % step, step)
    for index in range(1, C + 1):
        work["period tests"] += 1
        errors = Support(table.difference(index * step), work).scan(2 * K, carrier)
        if errors is not None:
            break
    else:
        return None, {}, work
    stride = index * step
    if N % stride or N // stride < 2 * K + 1:
        return None, {}, work
    terms = []
    for j in range(index):
        r = (anchor + j * step) % stride
        samples = Counter(table.value(r + i * stride) for i in range(2 * K + 1))
        value, frequency = samples.most_common(1)[0]
        if frequency <= K:
            return None, {}, work
        if value:
            terms.append((value, r, stride))
    residual = Table(
        N, [(w, r, d) for (r, d), w in table.terms.items()] + [(-w, r, d) for w, r, d in terms]
    )
    errors = Support(residual, work).scan(K)
    if errors is None:
        return None, {}, work
    terms.extend((residual.value(x), x, N) for x in errors)
    return (
        Table(N, terms),
        {"hull_steps": hull_steps, "period_index": index, "errors": errors},
        work,
    )


def wide():
    ambient = 2**155 * 3**42 * 5**9
    ml, mr = ambient // 2, ambient // 3
    D = gcd(ml, mr)
    background = [(2, 4, 12), (3, 4, 24), (5, 16, 36)]
    hole = 4 + 12 * (2**80 + 3)
    original = Table(ml, background)
    left = Table(ml, background + [(11, 1, ml), (-original.value(hole), hole, ml)])
    right = Table(mr, [(1, 0, 1), (2, 4, 9), (3, 1, mr)])
    left_message = left.project(D)
    restored, info, work = recover(left_message, 2, 6)
    assert info["period_index"] == 6 and info["hull_steps"][-1] == 12
    assert set(info["errors"]) == {1, hole} and restored is not None
    assert recover(left_message, 2, 5)[0] is None
    joint = restored.multiply(right.project(D))
    count = joint.measure(0, D - 1)
    # Independently count directly on C_ambient, using CRT on the written leaves.
    direct = sum(
        v * w * (ambient // flat[1])
        for ca, v in left.terms.items()
        for cb, w in right.terms.items()
        if (flat := intersect(ca, cb)) is not None
    )
    assert direct == count > 0 and lcm(ml, mr) == ambient
    key = select_first(D, lambda a, b: joint.measure(a, b))
    xl = select_first(ml, lambda a, b: left.measure(a, b, (key, D)))
    xr = select_first(mr, lambda a, b: right.measure(a, b, (key, D)))
    word = intersect((xl, ml), (xr, mr))[0]
    assert key == 1 and word == 1 and left.value(word) * right.value(word) > 0
    print(
        "ambient bits",
        ambient.bit_length(),
        "boundary bits",
        D.bit_length(),
        "hull steps",
        info["hull_steps"],
        "quotient index",
        info["period_index"],
        "errors",
        info["errors"],
        "work",
        dict(work),
    )
    print("direct and joined counts", count, "shared label", key, "physical word", word)


def small():
    rng = Random(3401)
    for N in (12, 18, 24, 36, 60, 100, 216):
        divisors = [d for d in range(1, N + 1) if N % d == 0]
        for _ in range(10):
            f = Table(
                N,
                [(rng.randrange(-3, 4), rng.randrange(N), rng.choice(divisors)) for _ in range(9)],
            )
            D = rng.choice(divisors)
            g = f.project(D)
            assert all(g.value(j) == sum(f.value(x) for x in range(j, N, D)) for j in range(D))
            assert Support(f, Counter()).scan(N) == [x for x in range(N) if f.value(x)]
            got, _, _ = recover(f, 1, D)
            if got is not None:
                assert all(got.value(x) == f.value(x) for x in range(N))
    print("brute composite projection and support checks", 70)


if __name__ == "__main__":
    small()
    wide()
