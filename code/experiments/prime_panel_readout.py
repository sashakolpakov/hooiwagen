"""Exact polynomial separator on small-prime divisibility bits of a native raw score.

A pair of child DPs returns the mass and squared raw residual for any requested
prime conjunction. Polynomial acquisition and prefix readout never index by the
product of the entire panel unless a requested Gram monomial actually uses it.

The two fixtures were selected by searching native primes, energy splits, coarse
residues and prime panels. Each is one occupied mixed branch at the true minimum.
The replay also measures sparse-state work of the direct full-intersection check.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import isqrt, lcm, prod

from flint import fmpz_mat


@dataclass(frozen=True)
class Branch:
    n: int
    p: int
    omega: int
    left_grade: int
    right_grade: int
    period: int
    left_class: int
    target: int


class PairMoments:
    def __init__(self, branch):
        self.branch = branch
        self.half = cache(self._half)
        self.at = cache(self._at)
        b = branch
        if (
            b.n < 2
            or b.n & (b.n - 1)
            or b.period < 1
            or min(b.left_grade, b.right_grade) < 0
            or pow(b.omega, b.n, b.p) != b.p - 1
            or b.target % b.p
        ):
            raise ValueError("Invalid dyadic native branch")
        self.h = tuple((pow(b.omega, i, b.p) + b.p // 2) % b.p - b.p // 2 for i in range(b.n))
        self.moduli = set()
        self.residue_entries = 0
        self.join_visits = 0
        self.queries = 0

    def _half(self, start, grade, modulus):
        """Count, first and second raw moments by suffix residue at exact grade."""
        if start >= len(self.h):
            return {0: (1, 0, 0)} if grade == 0 else {}
        out = {}
        for digit in range(-isqrt(grade), isqrt(grade) + 1):
            offset = digit * self.h[start]
            tail = self.half(start + 2, grade - digit * digit, modulus)
            for residue, (count, first, second) in tail.items():
                key = (offset + residue) % modulus
                c, a, b = out.get(key, (0, 0, 0))
                out[key] = (
                    c + count,
                    a + first + offset * count,
                    b + second + 2 * offset * first + offset * offset * count,
                )
        self.residue_entries += len(out)
        return out

    def _at(self, prefix, conjunction):
        """Return Σ1 and Σ(raw−target)² with both children's grade and raw classes."""
        self.queries += 1
        branch = self.branch
        period = branch.period
        modulus = lcm(period, conjunction)
        self.moduli.add(modulus)
        start = len(prefix)
        halves = []
        used_raw = 0
        for side, (grade, residue) in enumerate(
            (
                (branch.left_grade, branch.left_class),
                (branch.right_grade, branch.target - branch.left_class),
            )
        ):
            digits = prefix[side::2]
            energy = grade - sum(x * x for x in digits)
            if energy < 0:
                return 0, 0
            offset = sum(x * h for x, h in zip(digits, self.h[side::2]))
            used_raw += offset
            records = self.half(start + int(start % 2 != side), energy, modulus)
            half = {}
            self.join_visits += len(records)
            for raw_class, moments in records.items():
                if (offset + raw_class - residue) % period == 0:
                    # Fixing both residues modulo the factors determines a unique
                    # class modulo their lcm, including when the factors overlap.
                    half[raw_class % conjunction] = moments
            halves.append(half)
        shift = used_raw - branch.target
        count = square = 0
        self.join_visits += len(halves[0])
        for left, (nc, la, lb) in halves[0].items():
            right = halves[1].get((-shift - left) % conjunction)
            if right is None:
                continue
            nd, ra, rb = right
            number = nc * nd
            count += number
            square += (
                lb * nd
                + rb * nc
                + 2 * la * ra
                + 2 * shift * (la * nd + ra * nc)
                + shift * shift * number
            )
        return count, square

    def children(self, prefix):
        side = len(prefix) % 2
        grade = (self.branch.left_grade, self.branch.right_grade)[side]
        left = grade - sum(v * v for v in prefix[side::2])
        return (prefix + (d,) for d in range(-isqrt(left), isqrt(left) + 1))


def fit(moments, primes, degree):
    if (
        degree < 0
        or any(q < 2 or any(q % v == 0 for v in range(2, isqrt(q) + 1)) for q in primes)
        or len(set(primes)) != len(primes)
    ):
        raise ValueError("Distinct primes and nonnegative degree are required")
    monomials = [
        prod(A) for j in range(min(degree, len(primes)) + 1) for A in combinations(primes, j)
    ]
    gram = fmpz_mat([[moments.at((), lcm(a, b))[1] for b in monomials] for a in monomials])
    kernel, nullity = gram.nullspace()
    for j in range(nullity):
        coeff = [int(kernel[i, j]) for i in range(len(monomials))]
        value = sum(coeff)
        if value:
            return [(q, Fraction(c, value)) for q, c in zip(monomials, coeff) if c]
    return None


def read(moments, model):
    b = moments.branch
    stack = [()]
    words = set()
    queries = {}
    while stack:
        prefix = stack.pop()
        count = sum(c * moments.at(prefix, q)[0] for q, c in model)
        assert count.denominator == 1 and count >= 0
        queries[prefix] = int(count)
        if not count:
            continue
        if len(prefix) == b.n:
            assert count == 1 and sum(x * h for x, h in zip(prefix, moments.h)) == b.target
            words.add(prefix)
        else:
            stack.extend(moments.children(prefix))
    return words, queries


def audit_words(moments):
    b = moments.branch

    def block(d, grade):
        if d == 0:
            if grade == 0:
                yield ()
            return
        for v in range(-isqrt(grade), isqrt(grade) + 1):
            for tail in block(d - 1, grade - v * v):
                yield (v,) + tail

    for left in block(b.n // 2, b.left_grade):
        a = sum(h * x for h, x in zip(moments.h[::2], left))
        if (a - b.left_class) % b.period:
            continue
        for right in block(b.n // 2, b.right_grade):
            c = sum(h * x for h, x in zip(moments.h[1::2], right))
            if (c + b.left_class - b.target) % b.period == 0:
                yield tuple(v for pair in zip(left, right) for v in pair), a + c - b.target


def replay(branch, panel):
    moments = PairMoments(branch)
    assert fit(moments, panel, 0) is None
    model = fit(moments, panel, 1)
    assert model is not None
    acquired = sorted(moments.moduli)
    words, prefixes = read(moments, model)

    # Independent full-intersection implementation, run after the new selector.
    direct = PairMoments(branch)
    joint = prod(panel)
    assert direct.at((), joint)[1] == 0
    direct_words, direct_prefixes = read(direct, [(joint, Fraction(1))])
    assert words == direct_words and prefixes == direct_prefixes

    # Validate every returned prefix count against original physical words.
    raw = list(audit_words(moments))
    true = {x for x, delta in raw if delta == 0}
    assert words == true
    assert all(c == sum(x[: len(prefix)] == prefix for x in true) for prefix, c in prefixes.items())
    for d in (1, 2):
        for A in combinations(panel, d):
            q = prod(A)
            positive = [delta for _, delta in raw if delta % q == 0]
            assert any(positive)
            assert moments.at((), q) == (len(positive), sum(t * t for t in positive))
    assert all(sum(c for q, c in model if delta % q == 0) == int(delta == 0) for _, delta in raw)
    print("Branch and panel", branch, panel)
    print("Learned conjunction coefficients", [(q, str(c)) for q, c in model])
    print("Physical records, true targets, prefix queries", len(raw), len(words), len(prefixes))
    print("Compiled moduli, compared with the full intersection", acquired, max(direct.moduli))
    for label, solver in (("panel", moments), ("full", direct)):
        print(
            label,
            "suffix residue entries, scanned join entries, uncached moment queries",
            solver.residue_entries,
            solver.join_visits,
            solver.queries,
        )
    return raw, true


def native_shell_counts(branch):
    """Independent parent-shell audit by matching the two physical half residues."""
    b = branch
    bound = b.left_grade + b.right_grade
    h = tuple(pow(b.omega, i, b.p) for i in range(b.n))

    def half(positions):
        shells = [{} for _ in range(bound + 1)]

        def visit(site, grade, residue):
            if site == len(positions):
                layer = shells[grade]
                layer[residue] = layer.get(residue, 0) + 1
                return
            lim = isqrt(bound - grade)
            for x in range(-lim, lim + 1):
                visit(site + 1, grade + x * x, (residue + positions[site] * x) % b.p)

        visit(0, 0, 0)
        return shells

    left, right = half(h[::2]), half(h[1::2])
    return [
        sum(
            count * right[B - e].get((-r) % b.p, 0)
            for e in range(B + 1)
            for r, count in left[e].items()
        )
        for B in range(1, bound + 1)
    ]


if __name__ == "__main__":
    for branch, panel, minimum_count in (
        (Branch(8, 1873, 1093, 2, 7, 57, 3, 0), (2, 5, 7), 16),
        (Branch(16, 16481, 11479, 2, 3, 116, 41, 16481), (3, 5, 7), 32),
    ):
        replay(branch, panel)
        counts = native_shell_counts(branch)
        assert not any(counts[:-1]) and counts[-1] == minimum_count
        print("Unrestricted native shell counts through the branch grade", counts)
