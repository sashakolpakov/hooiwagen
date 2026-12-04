"""Decode a Gaussian residue polynomial without a supplied root or word.

The search uses only input basis rows of energy strictly above the trial cap.
It tries every change in up to two nonleading residue coefficients. Finite
exhaustive physical shell counts below are an independent post-search audit.
Requires python-flint.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt

from dyadic_quartic_inverse import phi
from flint import fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from reflected_quartic_pair import orbit_polynomial


def first_residue_prime(n, cap):
    step = 2 * n
    ell = (4 * cap + 3) // step * step + step - 3
    while not fmpz(ell).is_prime():
        ell += step
    assert ell > 4 * cap and ell % step == step - 3
    return ell


class ResidueList:
    def __init__(self, n, ell):
        self.n = n
        self.b = n // 2
        self.ell = ell
        self.i0 = next(x for x in range(ell) if x * x % ell == ell - 1)
        self.base = fmpz_mod_poly_ctx(ell)
        modulus = self.base([-self.i0] + [0] * (self.b - 1) + [1])
        assert modulus.is_irreducible()
        self.field = fq_default_ctx(modulus=modulus, var="a")
        self.polys = fq_default_poly_ctx(self.field)
        self.power = self.polys.gen() ** (ell + 3)
        self.group_order = ell**self.b - 1
        self.kernel_size = gcd(ell + 3, self.group_order)
        self.factors = {}
        self.roots_by_irreducible = {}
        self.work = Counter()

    def decode_irreducible(self, polynomial):
        # The Frobenius orbit of one tag root covers this entire factor.
        key = tuple(map(int, polynomial))
        if key in self.roots_by_irreducible:
            return self.roots_by_irreducible[key]
        roots = self.polys(list(key)).roots()
        assert len(roots) == polynomial.degree()
        w = roots[0][0]
        self.work["irreducible tag factors"] += 1
        found = set()
        if not w or w ** (self.group_order // self.kernel_size) == 1:
            self.work["power equations factored"] += 1
            for x, _ in (self.power - w).roots():
                assert x ** (self.ell + 3) == w
                for _ in range(polynomial.degree()):
                    found.add(tuple(map(int, x.to_list())))
                    x = x**self.ell
        self.roots_by_irreducible[key] = found
        return found

    def residue_candidates(self, coefficients):
        if coefficients not in self.factors:
            poly = self.base(list(coefficients))
            if not poly:
                raise ValueError("Expected a nonzero polynomial")
            self.work["base polynomials factored"] += 1
            self.factors[coefficients] = [
                factor
                for factor, _ in poly.factor()[1]
                if self.b % factor.degree() == 0
            ]
        for factor in self.factors[coefficients]:
            yield from self.decode_irreducible(factor)

    def local_polynomial(self, word):
        coeffs = orbit_polynomial(phi(word), self.b)
        return tuple((u + self.i0 * v) % self.ell for u, v in coeffs)

    def gaussian_digits(self, cap):
        assert 4 * cap < self.ell
        digits = {}
        for a in range(-isqrt(cap), isqrt(cap) + 1):
            edge = isqrt(cap - a * a)
            for d in range(-edge, edge + 1):
                key = (a + self.i0 * d) % self.ell
                assert key not in digits
                digits[key] = (a, d)
        return digits


def edit_level(polynomials, ell, count):
    for coeffs in polynomials:
        for indices in combinations(range(len(coeffs) - 1), count):
            for edits in product(range(1, ell), repeat=count):
                g = list(coeffs)
                for i, delta in zip(indices, edits, strict=True):
                    g[i] = (g[i] + delta) % ell
                yield tuple(g)


def trial(decoder, p, omega, grade, rows, max_edits):
    ell = decoder.ell
    suppliers = [tuple(row) for row in rows if energy(row) > grade]
    seeds = sorted({decoder.local_polynomial(row) for row in suppliers})
    digits = decoder.gaussian_digits(grade)
    seen_polynomials = set()
    tested_roots = set()
    hits = set()
    counts = []
    for edits in range(max_edits + 1):
        before = len(seen_polynomials), len(tested_roots), len(hits)
        for g in edit_level(seeds, ell, edits):
            if g in seen_polynomials:
                continue
            seen_polynomials.add(g)
            for root in decoder.residue_candidates(g):
                if root in tested_roots:
                    continue
                tested_roots.add(root)
                if not all(x in digits for x in root):
                    continue
                pairs = [digits[x] for x in root]
                word = tuple(a for a, _ in pairs) + tuple(d for _, d in pairs)
                if energy(word) == grade and evaluate(word, omega, p) == 0:
                    # Independent verification of the named polynomial event.
                    own = decoder.base(list(decoder.local_polynomial(word)))
                    assert own.gcd(decoder.base(list(g))).degree() > 0
                    if not hits:
                        source = next(
                            row
                            for row in suppliers
                            if sum(
                                x != y
                                for x, y in zip(
                                    decoder.local_polynomial(row), g, strict=True
                                )
                            )
                            == edits
                        )
                        print(
                            "first hit supplier energy, source polynomial, trial polynomial"
                        )
                        print(energy(source), decoder.local_polynomial(source), g)
                    hits.add(word)
        counts.append(
            tuple(
                current - old
                for current, old in zip(
                    (len(seen_polynomials), len(tested_roots), len(hits)),
                    before,
                    strict=True,
                )
            )
        )
    return hits, counts, len(suppliers), len(seeds)


def physical_shell(n, grade):
    if n == 0:
        if grade == 0:
            yield ()
        return
    for v in range(-isqrt(grade), isqrt(grade) + 1):
        for rest in physical_shell(n - 1, grade - v * v):
            yield (v, *rest)


def run(n, p, omega, cap, lll, edits):
    if not n >= 4 or n & (n - 1) or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("Expected dyadic n >= 4, split prime p and an order-2n root")
    rows = native_basis(n, p, omega)
    if lll:
        rows += reduce_rows(rows, 0.99)
    decoders = {}
    found = {}
    for grade in range(1, cap + 1):
        ell = first_residue_prime(n, grade)
        if ell not in decoders:
            decoders[ell] = ResidueList(n, ell)
        hits, costs, suppliers, seeds = trial(
            decoders[ell], p, omega, grade, rows, edits
        )
        print(
            "grade, ell, suppliers, seeds, (polynomials, roots, new native words) per edit level"
        )
        print(grade, ell, suppliers, seeds, costs)
        found[grade] = hits
        if hits:
            break
    for ell, decoder in decoders.items():
        print("ell and uncached field work", ell, dict(decoder.work))
    audit, ambient_counts = {}, {}
    for grade, hits in found.items():
        words = set()
        ambient_counts[grade] = 0
        for x in physical_shell(n, grade):
            ambient_counts[grade] += 1
            if not evaluate(x, omega, p):
                words.add(x)
        assert hits <= words
        audit[grade] = len(words)
    print(
        "degree, prime, root, independent complete native shell counts",
        n,
        p,
        omega,
        audit,
    )
    print("physical words checked by the independent audit", ambient_counts)
    true_min = next((grade for grade, number in audit.items() if number), None)
    result = next(((grade, min(hits)) for grade, hits in found.items() if hits), None)
    print(
        "first acquired grade and word", result, "audited minimum through cap", true_min
    )
    return found, audit


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--p", type=int, default=17)
    parser.add_argument("--omega", type=int, default=3)
    parser.add_argument("--cap", type=int, default=5)
    parser.add_argument("--lll", action="store_true")
    parser.add_argument("--edits", type=int, choices=(0, 1, 2), default=2)
    args = parser.parse_args()
    run(args.n, args.p, args.omega, args.cap, args.lll, args.edits)
