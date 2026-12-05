"""Read physical parents and complete donor runs from exact marginal moments."""

from collections import Counter
from itertools import pairwise, product
from math import comb

from flint import fmpq, fmpq_mat, fmpq_poly, fmpz_poly
from packed_replica_donors import subsets
from scalar_replica_windows import Replica, assemble, check, q, ternary_halves


def integral(x):
    if x.denominator != 1:
        raise ValueError("nonintegral coefficient in an integer support label")
    return int(x.numerator)


def integer_roots(coefficients):
    """Deterministically isolate all distinct roots on the integer grid."""
    polynomial = fmpq_poly(coefficients)
    if polynomial.degree() == 0:
        return []
    derivative = polynomial.derivative()
    if polynomial.gcd(derivative).degree():
        return None
    sturm = [polynomial, derivative]
    while remainder := -(sturm[-2] % sturm[-1]):
        sturm.append(remainder / abs(remainder[remainder.degree()]))

    def variation(x):
        values = [p(x) for p in sturm]
        if not values[0]:
            return None
        signs = [v > 0 for v in values if v]
        return sum(a != b for a, b in pairwise(signs))

    leading = abs(coefficients[-1])
    bound = 1 + (max(map(abs, coefficients[:-1])) + leading - 1) // leading
    low = variation(fmpq(-2 * bound - 1, 2))
    high = variation(fmpq(2 * bound + 1, 2))
    if low is None or high is None or low - high != polynomial.degree():
        return None
    todo = [(-bound, bound, low, high)]
    out = []
    while todo:
        a, b, before, after = todo.pop()
        if before == after:
            continue
        if a == b:
            if before - after != 1 or polynomial(a):
                return None
            out.append(a)
            continue
        mid = (a + b) // 2
        through = variation(fmpq(2 * mid + 1, 2))
        if through is None:
            return None
        todo.extend(((mid + 1, b, through, after), (a, mid, before, through)))
    return out


def solve_rectangular(rows):
    mat, _ = fmpq_mat(rows).rref()
    columns = mat.ncols() - 1
    output = [fmpq(0)] * columns
    for i in range(mat.nrows()):
        pivot = next((j for j in range(columns) if mat[i, j]), None)
        if pivot is None:
            if mat[i, columns]:
                return None
        else:
            output[pivot] = mat[i, columns]
    return output


def support_atoms(values):
    """Positive Hankel kernel certificate, then integer roots and their weights."""
    if not values[0]:
        return {}
    for size in range(1, (len(values) - 1) // 2 + 1):
        g = fmpq_mat([[values[i + j] for j in range(size)] for i in range(size)])
        if not g.det():
            continue
        sol = g.solve(fmpq_mat([[-values[i + size]] for i in range(size)]))
        if values[2 * size] + sum(sol[i, 0] * values[i + size] for i in range(size)):
            continue
        roots = integer_roots([integral(sol[j, 0]) for j in range(size)] + [1])
        assert roots is not None and len(roots) == size
        vandermonde = fmpq_mat([[r**i for r in roots] for i in range(size)])
        w = vandermonde.solve(fmpq_mat([[values[i]] for i in range(size)]))
        out = {r: integral(w[j, 0]) for j, r in enumerate(roots)}
        assert all(m > 0 for m in out.values())
        assert all(
            sum(m * r**i for r, m in out.items()) == v for i, v in enumerate(values)
        )
        return out
    return None


def translate_moments(x, row, out, bins, work):
    powers = [1]
    for _ in row[1:]:
        powers.append(powers[-1] * x)
    for e, coeffs in enumerate(bins):
        out[e] += sum(y * powers[e - j] * row[j] for j, y in enumerate(coeffs))
        work["binomial mark product terms"] += len(coeffs)


def named_mark_moments(arm, difference, degree, code, work):
    """Batch physical-code moments under one exact residue in actual root tiles."""
    mask_l = 0
    mask_r = 0
    for row in arm.left.values():
        for u in row:
            mask_l |= u.mask
    for row in arm.right.values():
        for v in row:
            mask_r |= v.mask
    common = mask_l & mask_r
    levels = min(
        max((w.mask & common).bit_count() for row in side.values() for w in row)
        for side in (arm.left, arm.right)
    )
    right = {}
    for label, group in arm.right.items():
        for v in group:
            h = code(v)
            terms = [h**e for e in range(degree + 1)]
            for mask in subsets(v.mask & common, levels):
                row = right.setdefault((label, mask), [0] * (degree + 1))
                for j, value in enumerate(terms):
                    row[j] += value
                work["right mark additions"] += len(terms)
    out = [0] * (degree + 1)
    bins = [[comb(i, j) for j in range(i + 1)] for i in range(degree + 1)]
    for s, group in arm.left.items():
        t = s - difference
        work["root left label checks"] += 1
        if t // arm.width != s // arm.width or (t, 0) not in right:
            continue
        for u in group:
            row = [0] * (degree + 1)
            for mask in subsets(u.mask & common, levels):
                values = right.get((t, mask))
                if values is None:
                    continue
                sign = -1 if mask.bit_count() % 2 else 1
                for j, value in enumerate(values):
                    row[j] += sign * value
                work["left signed mark additions"] += len(values)
            if row[0]:
                translate_moments(code(u), row, out, bins, work)
    return out


def decode_word(value, n, radix):
    word = []
    for _ in range(n):
        digit = (value + radix // 2) % radix - radix // 2
        word.append(digit)
        value = (value - digit) // radix
    assert not value
    return tuple(word)


def native_moment_control():
    n, p, w = 16, 1153, 194
    weights = [pow(w, i, p) for i in range(n)]
    prep = Counter()
    left = ternary_halves(weights, 2, p, 1, prep)
    right = ternary_halves(weights, 2, p, 0, prep)
    arm = Replica(left, right, p, 1, 97, prep)
    radix = 3

    def code(half):
        return sum(s * radix**i for i, s in half.word)

    work = Counter()
    marked = named_mark_moments(arm, 0, 8, code, work)
    assert support_atoms(marked[:7]) is None
    atoms = support_atoms(marked)
    assert atoms is not None
    words = {decode_word(h, n, radix): m for h, m in atoms.items()}
    audit = Counter(assemble(pair, n) for pair in arm.named(0, Counter()))
    assert words == audit and len(words) == 4 and set(words.values()) == {3}
    assert all(q(word) == 4 and check(word, weights, p) == 0 for word in words)
    print(
        "One batched exact physical readout",
        len(words),
        "parents",
        sum(words.values()),
        "histories, moments",
        len(marked),
        dict(prep),
        dict(work),
    )


class ProductMarks:
    """Extend exact moments of an unfiltered sum of two actual tapes."""

    def __init__(self, left, right, work):
        self.tapes = left, right
        self.current = [1] * len(left), [1] * len(right)
        self.sums = [len(left)], [len(right)]
        self.result = [len(left) * len(right)]
        self.work = work

    def extend(self, degree):
        while len(self.result) <= degree:
            e = len(self.result)
            for tape, powers, sums in zip(self.tapes, self.current, self.sums):
                for i, x in enumerate(tape):
                    powers[i] *= x
                sums.append(sum(powers))
                self.work["actual half power updates"] += len(tape)
            a, b = self.sums
            self.result.append(sum(comb(e, j) * a[j] * b[e - j] for j in range(e + 1)))
            self.work["root binomial terms"] += e + 1
        return self.result[: degree + 1]


def jump_pade(values, max_runs):
    order = 2 * max_runs
    jumps = [0]
    for e in range(1, order + 1):
        jumps.append(-sum(comb(e, j) * values[j] for j in range(e)))
    coefficients = [fmpq(1)]
    for e in range(1, order + 1):
        coefficients.append(
            -sum(jumps[j] * coefficients[e - j] for j in range(1, e + 1)) / e
        )
    rows = [
        [coefficients[e - j] for j in range(1, max_runs + 1)] + [-coefficients[e]]
        for e in range(max_runs + 1, order + 1)
    ]
    unknown = solve_rectangular(rows)
    if unknown is None:
        return None
    den = [fmpq(1), *unknown]
    num = [
        sum(den[j] * coefficients[e - j] for j in range(e + 1))
        for e in range(max_runs + 1)
    ]
    a, b = fmpq_poly(num), fmpq_poly(den)
    d = a.gcd(b)
    ends = []
    for source in (a // d, b // d):
        coeffs = [v / source[0] for v in source.coeffs()]
        if any(v.denominator != 1 for v in coeffs):
            return None
        roots = integer_roots([integral(v) for v in reversed(coeffs)])
        if roots is None:
            return None
        ends.append(roots)
    starts, stops = ends
    if len(stops) == len(starts) + 1:
        starts = [0, *starts]
    if len(starts) != len(stops):
        return None
    return list(zip(starts, stops))


def prefix_powers(size, degree):
    out = [size]
    for e in range(1, degree + 1):
        base = size ** (e + 1) - sum(comb(e + 1, j) * x for j, x in enumerate(out))
        value, rem = divmod(base, e + 1)
        assert not rem
        out.append(value)
    return out


def certify_runs(runs, size, actual):
    """Compare one signed root moment. Every pointwise slack is nonnegative."""
    previous = -1
    q_poly = fmpz_poly([1])
    for a, b in runs:
        if not previous < a < b <= size or a < 0:
            return False
        previous = b
        for u in (a, b):
            if 0 < u < size:
                q_poly *= fmpz_poly([1 - 2 * u, 2])
    if (q_poly[0] > 0) != bool(runs and runs[0][0] == 0):
        q_poly = -q_poly
    degree = q_poly.degree()
    if degree >= len(actual):
        return False
    predicted = 0
    for a, b in runs:
        l, r = prefix_powers(a, degree), prefix_powers(b, degree)
        predicted += sum(int(c) * (v - u) for u, v, c in zip(l, r, q_poly.coeffs()))
    measured = sum(int(c) * m for c, m in zip(q_poly.coeffs(), actual))
    assert predicted >= measured
    return predicted == measured


def acquire_runs(size, moments, max_runs, work):
    guess = 1
    while guess <= max_runs:
        marks = moments(2 * guess)
        work["tried Padé ranks"] += 1
        run = jump_pade(marks, guess)
        if run is not None and certify_runs(run, size, marks):
            return run
        work["failed exact rank proposals"] += 1
        if guess == max_runs:
            break
        guess = min(2 * guess, max_runs)
    return None


def run_controls():
    probe = [sum(i**j for i in (0, 3)) for j in range(5)]
    guess = jump_pade(probe, 1)
    assert guess == [(1, 3)] and not certify_runs(guess, 4, probe)
    correct = jump_pade(probe, 2)
    assert correct == [(0, 1), (3, 4)] and certify_runs(correct, 4, probe)

    for occupancy in product((0, 1), repeat=8):
        masses = [
            sum(j**d for j, present in enumerate(occupancy) if present)
            for d in range(9)
        ]
        readout = acquire_runs(8, lambda deg, row=masses: row[: deg + 1], 4, Counter())
        assert readout is not None
        assert {i for a, b in readout for i in range(a, b)} == {
            i for i, bit in enumerate(occupancy) if bit
        }

    # Actual fixed-support signed half tapes for f(2) over the prime 65537.
    left_raw = sorted(
        1 + sum(s << j for j, s in enumerate(bits, 1))
        for bits in product((-1, 1), repeat=7)
    )
    right_raw = sorted(
        -sum(s << j for j, s in enumerate(bits, 8))
        for bits in product((-1, 1), repeat=8)
    )
    l0, r1 = left_raw[0], right_raw[-1]
    removed = {49, 177}
    x = [(s - l0) // 4 for s in left_raw]
    y = [(r1 - t) // 4 for j, t in enumerate(right_raw) if j not in removed]
    grid = max(x) + max(y) + 1
    assert grid == 32768
    # Mixed-radix uniqueness, here checked directly on the half grids.
    assert (
        x == list(range(128)) and len(set(y)) == len(y) and all(t % 128 == 0 for t in y)
    )
    work = Counter()
    source = ProductMarks(x, y, work)
    runs = acquire_runs(grid, source.extend, 8, work)
    assert runs == [(0, 9984), (10112, 26368), (26496, 32768)]
    print(
        "Certified native donor cover",
        grid,
        "occupied",
        source.result[0],
        "runs",
        runs,
        "integer moment coordinates",
        len(source.result),
        "extra interval queries",
        0,
        dict(work),
    )
    print("All 256 binary patterns certified by exact moments")


if __name__ == "__main__":
    native_moment_control()
    run_controls()
