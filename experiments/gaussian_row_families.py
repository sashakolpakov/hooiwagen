"""Blind finite-place conductor phase search from nonminimum systematic rows.

The oracle-free search is run on every grade through the supplied budget. The
independent physical enumeration comes afterwards and is used only for audit.
Requires python-flint and the dependencies of folded_anchor_windows.
"""

from collections import Counter
from itertools import combinations, product
from math import factorial

from flint import fmpq_mat, fmpz_poly, nmod_mat
from folded_anchor_windows import energy, evaluate, native_basis
from gaussian_residue_list import ResidueList, first_residue_prime, physical_shell


def coords(value):
    return tuple(map(int, value.to_list()))


def total_degree(layer, size):
    return [
        exponent
        for exponent in product(range(layer + 1), repeat=size)
        if sum(exponent) == layer
    ]


def incr(exponent, i):
    return tuple(v + (j == i) for j, v in enumerate(exponent))


def plane_section(decoder, origin, directions, work):
    """Solve the base-scalar norm quadrics on a line or a two-plane."""
    ell, k = decoder.ell, len(directions)
    frob = ell ** (decoder.b // 2)
    if not k:
        if origin * origin**frob == 1:
            yield origin
        return
    if k > 2:
        for scalar in range(ell):
            yield from plane_section(
                decoder, origin + scalar * directions[-1], directions[:-1], work
            )
        return

    work["finite plane solves"] += 1
    monomials = [exp for grade in range(k + 1) for exp in total_degree(grade, k)]
    highest = total_degree(k + 1, k)
    top_ids = {exp: j for j, exp in enumerate(highest)}
    low_ids = {exp: j for j, exp in enumerate(monomials)}
    zero = (0,) * k
    units = [incr(zero, i) for i in range(k)]
    affine = [(zero, origin), *zip(units, directions)]
    terms = {zero: -decoder.field.one()}
    for exp, a in affine:
        for shift, b in affine:
            e = tuple(u + v for u, v in zip(exp, shift))
            terms[e] = terms.get(e, decoder.field.zero()) + a * b**frob

    n_top = len(highest)
    rows = []
    for shift in total_degree(k - 1, k):
        blocks = [[0] * (n_top + len(monomials)) for _ in range(decoder.b)]
        for exp, coeff in terms.items():
            e = tuple(u + v for u, v in zip(exp, shift))
            col = top_ids[e] if e in top_ids else n_top + low_ids[e]
            for j, val in enumerate(coords(coeff)):
                blocks[j][col] = val
        rows.extend(blocks)
    triangular, _ = nmod_mat(rows, ell).rref()
    assert all(triangular[j, j] == 1 for j in range(n_top))
    spectra = []
    for i in range(k):
        matrix = []
        for exp in monomials:
            e = incr(exp, i)
            if e in top_ids:
                matrix.append(
                    [
                        -int(triangular[top_ids[e], n_top + j]) % ell
                        for j in range(len(monomials))
                    ]
                )
            else:
                matrix.append([int(e == other) for other in monomials])
        spectra.append(
            [int(root) for root, _ in nmod_mat(matrix, ell).charpoly().roots()]
        )
    for scalars in product(*spectra):
        value = origin
        for a, v in zip(scalars, directions):
            value = value + a * v
        if value * value**frob == 1:
            yield value


def decode_angle(decoder, eta, grade, p, omega, work):
    """Factor the power equation, then enumerate only affordable pivot digits."""
    ell, b = decoder.ell, decoder.b
    m = b // 2
    if eta ** (decoder.group_order // decoder.kernel_size) != 1:
        return set()
    digits = decoder.gaussian_digits(grade)
    candidates = [
        pivot
        for pivot in product(digits, repeat=m)
        if sum(a * a + c * c for v in pivot for a, c in (digits[v],)) <= grade
    ]
    basis = [decoder.field.gen() ** i for i in range(b)]
    found = set()
    for theta, _ in (decoder.power - eta).roots():
        if theta * theta ** (ell**m) != 1:
            continue
        columns = [coords(v ** (ell**m) - theta * v) for v in basis]
        kernel, dim = nmod_mat(columns, ell).transpose().nullspace()
        assert dim == m
        reduced, _ = nmod_mat(
            [[int(kernel[j, i]) for j in range(b)] for i in range(dim)], ell
        ).rref()
        rows = [[int(reduced[i, j]) for j in range(b)] for i in range(dim)]
        work["solvable phase lines"] += 1
        for pivot in candidates:
            work["pivot trials"] += 1
            coeff = [
                sum(v * row[j] for v, row in zip(pivot, rows)) % ell for j in range(b)
            ]
            if any(v not in digits for v in coeff):
                continue
            word = tuple(digits[v][0] for v in coeff) + tuple(
                digits[v][1] for v in coeff
            )
            if energy(word) == grade and not evaluate(word, omega, p):
                found.add(word)
    return found


def strict_phase_seeds(decoder, p, omega, grade):
    ell = decoder.ell
    assert ell != p
    power = (ell + 3) * (ell ** (decoder.b // 2) - 1)
    points = set()
    for row in native_basis(decoder.n, p, omega):
        if energy(row) <= grade:
            continue
        v = decoder.field(
            [(row[j] + decoder.i0 * row[j + decoder.b]) % ell for j in range(decoder.b)]
        )
        if not v.is_zero():
            points.add(coords(v**power))
    return points


def search_grade(n, p, omega, grade, max_dimension):
    ell = first_residue_prime(n, grade)
    decoder = ResidueList(n, ell)
    points = strict_phase_seeds(decoder, p, omega, grade)
    seeds = [decoder.field(list(v)) for v in sorted(points)]
    found, priced = set(), {}
    work = Counter()
    counts = []
    for k in range(max_dimension + 1):
        for subset in combinations(seeds, k + 1):
            origin = subset[0]
            directions = [v - origin for v in subset[1:]]
            if k and nmod_mat([coords(v) for v in directions], ell).rank() != k:
                continue
            work["independent charts"] += 1
            for eta in plane_section(decoder, origin, directions, work):
                key = coords(eta)
                if key not in priced:
                    priced[key] = decode_angle(decoder, eta, grade, p, omega, work)
                found.update(priced[key])
        counts.append(len(found))
    return counts, found, len(seeds), len(priced), work


def run(p, omega, cap, expected_counts):
    for grade in range(1, cap + 1):
        counts, found, seeds, keys, work = search_grade(8, p, omega, grade, 3)
        actual = {
            tuple(f) for f in physical_shell(8, grade) if not evaluate(f, omega, p)
        }
        assert found <= actual
        if grade < cap:
            assert not actual
        else:
            assert counts == expected_counts, (counts, expected_counts)
            assert len(actual) == 16
        print(
            f"p={p} grade={grade} seeds={seeds} cumulative={counts} "
            f"actual={len(actual)} angles={keys} {dict(work)}",
            flush=True,
        )


def v5(integer):
    if not integer:
        raise ValueError("zero has no finite valuation")
    depth = 0
    while integer % 5 == 0:
        integer //= 5
        depth += 1
    return depth


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    return [
        next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)
    ]


def local_generators(candidates):
    """Select actual prefix rows generating their module over Z_(5)."""
    candidates = [(label, poly) for label, poly in candidates if poly]
    degree = max(int(poly.degree()) for _, poly in candidates)
    matrix = fmpq_mat(
        [[int(poly[j]) for j in range(degree + 1)] for _, poly in candidates]
    )
    selected = pivot_columns(matrix.transpose())
    cols = pivot_columns(
        fmpq_mat([[matrix[i, j] for j in range(matrix.ncols())] for i in selected])
    )
    projected = fmpq_mat([[matrix[i, j] for j in cols] for i in range(matrix.nrows())])
    swaps = 0
    while True:
        square = fmpq_mat(
            [[projected[i, j] for j in range(len(cols))] for i in selected]
        )
        coordinates = projected * square.inv()
        bad = next(
            (
                (i, j)
                for i in range(coordinates.nrows())
                for j in range(coordinates.ncols())
                if (c := coordinates[i, j]) and v5(c.p) < v5(c.q)
            ),
            None,
        )
        if bad is None:
            return [candidates[i] for i in selected], swaps
        i, j = bad
        selected[j] = i
        swaps += 1


def five_adic_prefixes(maps, precision):
    """Written univariate rational maps; the procedure receives no parameter values."""
    one = fmpz_poly([1])
    records = [((), one)]
    exchanges = 0
    for numerator, denominator in maps:
        for level in range(precision):
            width = 5**level
            binomial = one
            for j in range(width):
                binomial *= numerator - j * denominator
            common = factorial(width) * denominator**width
            factors = [common**4 - (binomial - d * common) ** 4 for d in range(5)]
            extensions = [
                (label + (d,), poly * factor)
                for label, poly in records
                for d, factor in enumerate(factors)
            ]
            records, swaps = local_generators(extensions)
            exchanges += swaps
    return {label for label, _ in records}, exchanges


def fourth_phase(decoder, triangle):
    """Compute the fourth quartic norm-one point on the plane, with multiplicity."""
    assert decoder.b == 4
    ell = decoder.ell
    gamma_power = ell**2
    a, b, c = [decoder.field(list(key)) for key in triangle]
    for origin, second, third in ((a, b, c), (b, c, a), (c, a, b)):
        x, y = second - origin, third - origin
        xb, yb = x**gamma_power, y**gamma_power
        pp, qq, rr = coords(x * xb), coords(y * yb), coords(x * yb + y * xb)
        for i, j in combinations(range(decoder.b), 2):
            det = (pp[i] * qq[j] - pp[j] * qq[i]) % ell
            if not det:
                continue
            scale = pow(det, -1, ell)
            s = (rr[i] * qq[j] - rr[j] * qq[i]) * scale % ell
            t = (pp[i] * rr[j] - pp[j] * rr[i]) * scale % ell
            inv = pow(1 - s * t, -1, ell)
            candidate = origin + ((1 - s) * inv % ell) * x + ((1 - t) * inv % ell) * y
            assert candidate * candidate**gamma_power == 1
            return coords(candidate)
    raise AssertionError(
        "Distinct quartic norm-one points had no independent distance pair"
    )


def extend_secants(decoder, pool, past):
    new = set()
    for triangle in combinations(sorted(pool), 3):
        if triangle in past:
            continue
        new.add(fourth_phase(decoder, triangle))
        past.add(triangle)
    pool.update(new)


def secant_replay(p, omega, cap):
    for grade in range(1, cap + 1):
        decoder = ResidueList(8, first_residue_prime(8, grade))
        pool = strict_phase_seeds(decoder, p, omega, grade)
        past, seen, found = set(), set(), set()
        widths, counts, tests = [], [], []
        work = Counter()
        for depth in range(3):
            for phase in pool - seen:
                found.update(
                    decode_angle(
                        decoder, decoder.field(list(phase)), grade, p, omega, work
                    )
                )
            seen.update(pool)
            widths.append(len(pool))
            counts.append(len(found))
            if depth == 2:
                break
            extend_secants(decoder, pool, past)
            tests.append(len(past))
        actual = {
            tuple(f) for f in physical_shell(8, grade) if not evaluate(f, omega, p)
        }
        assert found <= actual
        if grade == cap:
            assert counts == ([0, 0, 16] if p == 97 else [0, 0, 0])
        else:
            assert not actual
        print(
            f"secants p={p} grade={grade} phase widths={widths} cumulative native={counts} "
            f"cumulative triple solves={tests} {dict(work)}",
            flush=True,
        )


def closed_secant_control():
    p, omega, grade = 241, 44, 5
    decoder = ResidueList(8, first_residue_prime(8, grade))
    pool = strict_phase_seeds(decoder, p, omega, grade)
    past, widths = set(), [len(pool)]
    while True:
        extend_secants(decoder, pool, past)
        widths.append(len(pool))
        if widths[-2] == widths[-1]:
            break
        assert len(pool) <= 15
    assert widths == [4, 6, 13, 15, 15] and len(past) == 455
    work = Counter()
    for phase in pool:
        assert not decode_angle(
            decoder, decoder.field(list(phase)), grade, p, omega, work
        )
    print(
        f"closed p={p} grade={grade} widths={widths} triple solves={len(past)} {dict(work)}",
        flush=True,
    )


def test_projective_cancellation():
    # The written row has all components deep in the prime at the audit points.
    # Divide over Q(A), retaining the pivot's nonzero domain for the audit.
    x = fmpz_poly([-1, 1])
    content_scale = 5**50
    original = [content_scale**2 * x, content_scale * x**2, x**3]
    maps = []
    for coeff in original[1:]:
        g = coeff.gcd(original[0])
        maps.append((coeff // g, original[0] // g))
    labels, swaps = five_adic_prefixes(maps, 1)
    actual = set()
    for y in range(1, 26):
        a = 1 + content_scale * y
        values = [int(poly(a)) for poly in original]
        assert min(map(v5, values)) >= 150
        assert values[1:] == [values[0] * y, values[0] * y * y]
        actual.add((y % 5, y * y % 5))
    assert actual <= labels
    print(
        f"projective p-adic digit audit: {len(actual)} attained, {len(labels)} retained, {swaps} DVR exchanges",
        flush=True,
    )


def test_primitive_row_tree():
    # For n=4 the nontrivial Gaussian automorphism sends X to -X already in R.
    # A(W)=W-tau(W) has the full one-dimensional nullity bound at every digit.
    depth = 3
    solutions = [(0, 0)]
    counts = []
    for s in range(depth):
        modulus = 5 ** (s + 1)
        candidates = [
            (a + 5**s * x, b + 5**s * y)
            for a, b in solutions
            for x, y in product(range(5), repeat=2)
        ]
        solutions = [(a, b) for a, b in candidates if 2 * b % modulus == 0]
        counts.append(len(solutions))
    assert counts == [5, 25, 125]
    assert set(solutions) == {(i, 0) for i in range(125)}
    print(f"primitive row kernel through three digits: {counts}", flush=True)


if __name__ == "__main__":
    test_projective_cancellation()
    test_primitive_row_tree()
    run(97, 8, 4, [0, 0, 0, 16])
    run(241, 44, 5, [0, 0, 0, 0])
    secant_replay(97, 8, 4)
    secant_replay(241, 44, 5)
    closed_secant_control()
