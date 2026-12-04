"""Identify a sparse physical mark and read its original-prime target.

For each feature g_i the formal word polynomial has coefficients g_i(x) and
a separate injective base-three packing of the physical word. A polynomial
relation among Euler derivatives therefore means the literal per-word equations
sum_i P_i(D(x)) g_i(x)=0 mod p. This replay acquires a one-dimensional relation
space, factors its common pivot, then queries weighted physical bit blocks.
The dictionaries and fixtures are described in main().
"""

from collections import Counter
from dataclasses import dataclass
from math import comb, isqrt

from flint import nmod_mat, nmod_poly


def center(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


@dataclass(frozen=True)
class Shell:
    n: int
    p: int
    omega: int
    energy: int
    rows: tuple
    affine_digit_sum: bool

    @property
    def weights(self):
        return tuple(pow(self.omega, i, self.p) for i in range(self.n))

    def marks(self, score):
        if self.affine_digit_sum:
            return (1, score[0])
        return (int(score[0] >= 0), int(score[1] >= 1))

    def digits(self):
        return ((1,),) + (tuple(range(isqrt(self.energy) + 1)),) * (self.n - 1)

    def transitions(self, i, grade, score, allowed):
        for digit in allowed:
            cost = grade + digit * digit
            if cost <= self.energy and (i + 1 < self.n or cost == self.energy):
                yield (
                    digit,
                    (cost, tuple(z + digit * r[i] for z, r in zip(score, self.rows))),
                )


def relation(shell, degree):
    """Keep a degree-unisolvent list per attained additive grade/score state.

    Translating a residue preserves distinctness. The distinct first d+1
    labels span degree-d monomial evaluations, and marks are fixed in a
    terminal state. Thus truncation preserves the complete packed kernel.
    """
    p = shell.p
    states = {(0, (0,) * len(shell.rows)): {0}}
    peak, transitions = 1, 0
    for i, (h, digits) in enumerate(zip(shell.weights, shell.digits())):
        after = {}
        for (grade, score), labels in states.items():
            for digit, key in shell.transitions(i, grade, score, digits):
                kept = after.setdefault(key, set())
                transitions += 1
                for s in labels:
                    if len(kept) == degree + 1:
                        break
                    kept.add((s + digit * h) % p)
        states = after
        peak = max(peak, sum(map(len, states.values())))

    rows = []
    for (_, score), labels in states.items():
        for s in labels:
            powers = [pow(s, j, p) for j in range(degree + 1)]
            rows.append([v * a % p for v in shell.marks(score) for a in powers])
    matrix = nmod_mat(rows, p)
    kernel, nullity = matrix.nullspace()
    if nullity != 1:
        raise ValueError("These two fixtures require one exact polynomial relation")
    coeff = [int(kernel[i, 0]) for i in range(2 * (degree + 1))]
    forms = [nmod_poly(coeff[i : i + degree + 1], p) for i in (0, degree + 1)]
    pivot = forms[0].gcd(forms[1])
    constants = [poly // pivot for poly in forms]
    assert all(poly.degree() == 0 for poly in constants)
    assert all(poly == pivot * b for poly, b in zip(forms, constants))
    roots = sorted(int(s) for s, mult in pivot.roots() if mult == 1)
    assert len(roots) == pivot.degree() == degree and 0 in roots
    return (
        roots,
        tuple(int(b[0]) for b in constants),
        (peak, transitions, len(rows), matrix.rank()),
    )


def weighted_query(shell, digits, zero_filter, mark, work):
    """Evaluate the sum at the packing variable one. All arithmetic is mod p."""
    p, degree = shell.p, len(zero_filter) - 1
    states = {(0, (0,) * len(shell.rows)): [1] + [0] * degree}
    for i, (h, choices) in enumerate(zip(shell.weights, digits)):
        after = {}
        for digit in choices:
            shift = (digit * h) % p
            translate = [
                [comb(j, k) * pow(shift, j - k, p) % p for k in range(j + 1)]
                for j in range(degree + 1)
            ]
            for (grade, score), moments in states.items():
                for _, key in shell.transitions(i, grade, score, (digit,)):
                    out = after.setdefault(key, [0] * (degree + 1))
                    for j, row in enumerate(translate):
                        out[j] = (out[j] + sum(a * b for a, b in zip(row, moments))) % p
                    work["moment transitions"] += 1
        states = after
    work["moment queries"] += 1
    total = 0
    for (_, score), moments in states.items():
        physical = sum(a * b for a, b in zip(mark, shell.marks(score)))
        total += physical * sum(a * b for a, b in zip(zero_filter, moments))
    return total % p


def read_word(shell, roots, mark):
    p = shell.p
    polynomial = nmod_poly([1], p)
    for r in roots:
        if r:
            polynomial *= nmod_poly([1, -pow(r, -1, p)], p)
    assert polynomial(0) == 1 and all(int(polynomial(r)) == 0 for r in roots if r)
    zero_filter = tuple(map(int, polynomial.coeffs()))
    work, digits = Counter(), list(shell.digits())
    total = weighted_query(shell, digits, zero_filter, mark, work)
    assert total != 0
    for i in range(shell.n):
        for bit in range(isqrt(shell.energy).bit_length() - 1, -1, -1):
            old = digits[i]
            ones = tuple(z for z in old if (z >> bit) & 1)
            if not ones or len(ones) == len(old):
                continue
            digits[i] = ones
            value = weighted_query(shell, digits, zero_filter, mark, work)
            if value:
                total = value
            else:
                digits[i] = tuple(z for z in old if z not in ones)
    assert all(len(v) == 1 for v in digits)
    word = tuple(v[0] for v in digits)
    assert sum(z * z for z in word) == shell.energy and word[0] == 1
    assert sum(z * h for z, h in zip(word, shell.weights)) % p == 0
    scores = tuple(sum(z * h for z, h in zip(word, row)) for row in shell.rows)
    assert sum(a * b for a, b in zip(mark, shell.marks(scores))) % p == total
    return word, work


def enumerate_grade(shell, grade, choices):
    def visit(i, remaining, prefix):
        if i == shell.n:
            if remaining == 0:
                yield prefix
            return
        for d in choices[i]:
            if d * d <= remaining:
                yield from visit(i + 1, remaining - d * d, (*prefix, d))

    return visit(0, grade, ())


def audit(shell, roots, mark, word):
    """Independent complete chart audit and original signed lower-shell checks."""
    h = shell.weights
    counts, all_labels, individual, sparse_labels, hits = (
        Counter(),
        set(),
        [set(), set()],
        set(),
        [],
    )
    for x in enumerate_grade(shell, shell.energy, shell.digits()):
        scores = tuple(sum(a * b for a, b in zip(x, row)) for row in shell.rows)
        values = shell.marks(scores)
        s = sum(a * b for a, b in zip(x, h)) % shell.p
        counts["chart words"] += 1
        all_labels.add(s)
        for support, v in zip(individual, values):
            if v % shell.p:
                support.add(s)
        if sum(a * b for a, b in zip(mark, values)) % shell.p:
            sparse_labels.add(s)
        if not s:
            hits.append(x)
    assert hits == [word] and set(roots) == sparse_labels
    lower_counts = []
    for e in range(1, shell.energy):
        radius = isqrt(e)
        signed = (tuple(range(-radius, radius + 1)),) * shell.n
        nonzero = sum(
            sum(a * b for a, b in zip(x, h)) % shell.p == 0
            for x in enumerate_grade(shell, e, signed)
        )
        lower_counts.append(nonzero)
    assert not any(lower_counts)
    return (
        counts["chart words"],
        len(all_labels),
        tuple(map(len, individual)),
        lower_counts,
    )


def main():
    # The n16 arm uses only the digit sum and the constant. The energy-five
    # split into four more ones or one two suggested the choice.
    large = Shell(16, 65537, 2, 5, ((1,) * 16,), True)
    # The n8 pair was found by inspecting small split primes, q in {7,13,31},
    # and the first 32 scales with raw threshold 0 or 1. The two tests are
    # marks, so neither test is required to preserve all native words.
    n, p, omega, q = 8, 257, 249, 13
    rows = tuple(
        tuple(
            center((q * center(t * pow(omega, i, p), p) + p // 2) // p, q)
            for i in range(n)
        )
        for t in (18, 22)
    )
    small = Shell(n, p, omega, 5, rows, False)
    for shell, degree in ((large, 15), (small, 2)):
        assert pow(shell.omega, shell.n, shell.p) == shell.p - 1
        roots, mark, acquisition = relation(shell, degree)
        word, readout = read_word(shell, roots, mark)
        result = audit(shell, roots, mark, word)
        print("Native n,p,omega", shell.n, shell.p, shell.omega)
        print(
            "Source words, distinct labels, individual label supports, lower full-shell counts",
            result,
        )
        print(
            "Acquisition peak stored labels, transitions, terminal rows, matrix rank",
            acquisition,
        )
        print(
            "Sparse roots, mark mod p, recovered energy and word",
            roots,
            mark,
            shell.energy,
            word,
        )
        print("Bit-block readout", dict(readout))


if __name__ == "__main__":
    main()
