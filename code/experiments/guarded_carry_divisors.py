"""Acquire a split divisor from an input carry graph at an exact native grade."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import comb

from flint import fmpq_mat, fmpz_mat
from folded_anchor_windows import evaluate
from gaussian_rejected_orbits import RotationCounts
from gaussian_residue_list import physical_shell
from sympy import Poly, factorint, symbols


def gaussian_gcd(a, b):
    while b != (0, 0):
        x, y = a
        u, v = b
        norm = u * u + v * v
        q = (2 * (x * u + y * v) + norm) // (2 * norm)
        r = (2 * (y * u - x * v) + norm) // (2 * norm)
        a, b = b, (x - q * u + r * v, y - q * v - r * u)
    return a


def monomials(n, degree):
    if not n:
        yield ()
        return
    for a in range(degree + 1):
        for tail in monomials(n - 1, degree - a):
            yield (a, *tail)


def hnf(rows):
    return [[int(x) for x in row] for row in fmpz_mat(rows).hnf().table() if any(row)]


def carry_moment_span(n, edges, degree):
    """Integer span of monomial evaluations on all length-n half-turn paths."""
    outgoing = defaultdict(list)
    for edge in edges:
        outgoing[edge[:-1]].append(edge[1:])
    stages = [list(monomials(j, degree)) for j in range(n + 1)]
    maps = []
    for j in range(n):
        before = {a: i for i, a in enumerate(stages[j])}
        maps.append([(before[a[:-1]], a[-1]) for a in stages[j + 1]])
    accepted, count = [], 0
    for start in outgoing:
        # The labels read at steps j are the first coordinate of the current vertex.
        states = {start: ([[1]], 1)}
        for j in range(n):
            neighbors = defaultdict(list)
            sizes = Counter()
            for current, (basis, size) in states.items():
                digit = current[0]
                powers = [digit**k for k in range(degree + 1)]
                extended = [[row[i] * powers[k] for i, k in maps[j]] for row in basis]
                for tail in outgoing.get(current, ()):
                    neighbors[tail].extend(extended)
                    sizes[tail] += size
            states = {end: (hnf(rows), sizes[end]) for end, rows in neighbors.items()}
        opposite = tuple(-v for v in start)
        if opposite in states:
            basis, size = states[opposite]
            accepted.extend(basis)
            count += size
    return hnf(accepted), stages[n], count


def kernel_divisor(norm_columns, grade_columns):
    outputs = hnf([g + n for g, n in zip(grade_columns, norm_columns)])
    generator = (0, 0)
    for row in outputs:
        if not any(row[:-2]):
            generator = gaussian_gcd(generator, tuple(row[-2:]))
    return generator


def main():
    n, p, omega, e, m, width = 4, 17, 9, 15, 7, 4
    counted = RotationCounts(n, p, omega, m, width, e)
    native_alphabet = counted.legal[e]
    centered = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    A = fmpq_mat(
        [
            [centered[(i + j) % n] * (-1) ** ((i + j) // n) for i in range(n)]
            for j in range(n)
        ]
    )
    inverse = A.inv() * p
    assert all(v.q == 1 for v in inverse.entries())
    # The carry bound is obtained from the same exact grade DP.
    hmax = (len(native_alphabet) - 1) // 2
    assert (
        len(native_alphabet) < m
        and {p * h % m for h in range(-hmax, hmax + 1)} == native_alphabet
    )
    alphabet = {p * h % m: h for h in range(-hmax, hmax + 1)}
    edges = [
        tuple(alphabet[t] for t in key)
        for key, count in counted.suffix[0][e].items()
        if count and all(t in alphabet for t in key)
    ]
    span, exponents, total = carry_moment_span(n, edges, 6)
    h = symbols("h0:4")
    x = [sum(int(inverse[i, j]) * h[j] for j in range(n)) for i in range(n)]
    a, b, c, d = x
    g = sum(v * v for v in x) - e
    nm = [a * a - c * c + 2 * b * d, 2 * a * c - b * b + d * d]
    feature_exprs = x + nm + [v * g**j for j in (1, 2) for v in nm]
    records = []
    for expr in feature_exprs:
        coeff = Poly(expr, *h).as_dict()
        records.append([int(coeff.get(alpha, 0)) for alpha in exponents])
    matrix = fmpz_mat(span) * fmpz_mat(records).transpose()
    rows = [[int(v) for v in row] for row in matrix.table()]
    linear_index = abs(int(fmpz_mat(hnf([row[:n] for row in rows])).det()))
    assert linear_index == p
    sizes = []
    for depth in range(3):
        div = kernel_divisor(
            [row[4:6] for row in rows], [row[6 : 6 + 2 * depth] for row in rows]
        )
        sizes.append(sum(a * a for a in div))
    print(
        f"grade={e} local edges={len(edges)} accepted walks={total} monomial dimension={comb(n + 6, 6)} "
        f"integer span rank={len(span)} linear index={linear_index} norm-ideal indices={sizes}"
    )
    assert total == 32 and sizes[0] == p and sizes[2] == 9 * p
    primes = list(factorint(sizes[-1] // p))
    assert primes == [3]
    # Independent physical check only after calling the moment selector.
    native = [w for w in physical_shell(n, e) if not evaluate(w, omega, p)]
    assert len(native) == 16 and abs(int(fmpz_mat(hnf(native)).det())) == p
    T = symbols("T")
    split = Poly(T**n + 1, T, modulus=primes[0]).factor_list()[1]
    oriented_counts = []
    for phi, _ in split:
        oriented_counts.append(
            sum(
                Poly(sum(y * T**j for j, y in enumerate(w)), T, modulus=3)
                .rem(phi)
                .is_zero
                for w in native
            )
        )
    assert oriented_counts == [8, 8]
    first = next(
        k
        for k in range(1, e + 1)
        if any(not evaluate(w, omega, p) for w in physical_shell(n, k))
    )
    print(
        f"new rational prime={primes[0]} native words={len(native)} orientation counts={oriented_counts} "
        f"original minimum={first}"
    )


def signed_rotate(row):
    return [-row[-1], *row[:-1]]


def ideal_basis(rows):
    extended = []
    for row in hnf(rows):
        for _ in range(len(row)):
            extended.append(row)
            row = signed_rotate(row)
    return hnf(extended)


def half_moment_span(n, p, omega, grade):
    """Native residue-boundary walks, joined in quadratic moment coordinates."""
    half = n // 2
    pairs = list(combinations_with_replacement(range(half), 2))
    wm = pow(omega, half, p)
    left, right = [], []
    for k in range(grade + 1):
        l, r = defaultdict(list), defaultdict(list)
        for w in physical_shell(half, k):
            u = evaluate(w, omega, p)
            phi = [1, *w, *[w[i] * w[j] for i, j in pairs]]
            l[u].append(phi)
            r[-wm * u % p].append(phi)
        left.append(l)
        right.append(r)
    all_pairs = list(combinations_with_replacement(range(n), 2))
    indices = {ij: half + 1 + h for h, ij in enumerate(pairs)}

    def combine(a, b):
        linear = [v * b[0] for v in a[1 : half + 1]] + [
            v * a[0] for v in b[1 : half + 1]
        ]
        quad = []
        for i, j in all_pairs:
            if j < half:
                quad.append(a[indices[i, j]] * b[0])
            elif i >= half:
                quad.append(a[0] * b[indices[i - half, j - half]])
            else:
                quad.append(a[1 + i] * b[1 + j - half])
        return linear + quad

    output = []
    count = 0
    matched = 0
    for i in range(grade + 1):
        l, r = left[i], right[grade - i]
        for u in l.keys() & r.keys():
            count += len(l[u]) * len(r[u])
            matched += 1
            left_basis, right_basis = hnf(l[u]), hnf(r[u])
            output.extend(combine(a, b) for a in left_basis for b in right_basis)
    return (hnf(output) if output else []), count, matched


def product_rows(n, scale, span):
    out = []
    for row in span:
        r = [0] * n
        for c, (i, j) in zip(
            row[n:], combinations_with_replacement(range(n), 2), strict=True
        ):
            for d in [i + scale * j] if i == j else [i + scale * j, j + scale * i]:
                r[d % n] += c * (1 if (d // n) % 2 == 0 else -1)
        out.append(r)
    return out


def first_shell():
    n, p, w, e = 16, 1889, 31, 5
    found = []
    for k in range(1, e + 2):
        Z, count, matches = half_moment_span(n, p, w, k)
        found.append(Z)
        print(
            f"boundary grade={k} actual={count} joined residue bins={matches} quadratic integer rank={len(Z)}",
            flush=True,
        )
    assert not any(found[: e - 1])
    true, other = found[e - 1 :]
    det = int(fmpz_mat(hnf([z[:n] for z in true])).det())
    assert det == p
    costs = {}
    orientations = {}
    for scale in range(1, 2 * n, 2):
        first = product_rows(n, scale, true)
        next_rows = product_rows(n, scale, other)
        zero = [0] * n
        # The (q-e) guard is identically zero on grade e, one on e+1.
        augmented = hnf([zero + x for x in first] + [x + x for x in next_rows])
        guarded = ideal_basis([row[n:] for row in augmented if not any(row[:n])])
        raw = ideal_basis(first + next_rows)
        safeguarded = int(fmpz_mat(guarded).det()) // (p * p)
        unguarded = int(fmpz_mat(raw).det()) // (p * p)
        extra = {l for l in factorint(safeguarded) if l not in (2, p)}
        if extra:
            costs[scale] = (unguarded, safeguarded, extra)
            for prime in extra:
                orientations[scale, prime] = [
                    r
                    for r in range(prime)
                    if pow(r, n, prime) == prime - 1
                    and all(evaluate(row, r, prime) == 0 for row in guarded)
                ]
    assert costs == {31: (1, 97**2, {97})}
    roots = orientations[31, 97]
    assert len(roots) == 2 and roots[0] * roots[1] % 97 == 1
    print(
        f"split prime factors from guarded row evaluation: {orientations}", flush=True
    )
    print(
        f"first-shell linear determinant={det} strict odd divisor improvements={costs}",
        flush=True,
    )


if __name__ == "__main__":
    main()
    first_shell()
