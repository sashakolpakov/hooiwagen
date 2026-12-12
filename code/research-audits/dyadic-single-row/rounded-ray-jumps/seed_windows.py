"""Exact one-sided windows for determinant-radius list decoding from a strict seed.

Run 'python3 -B seed_windows.py' for a finite comparison with explicit
thresholds. Inputs are the integer columns of M, integer slopes v with Mv=0,
a rational Gram and its integral dyadic unary mark, a rational strict seed,
a squared cap B and fixed rational gamma > 1. Return maximal windows on both
sides in one period, together with exact direction indices and call counts.
No list decoder is run. Depends on arbitrary.py and SymPy.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor, lcm
from operator import index

from sympy import Matrix, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form

from arbitrary import arbitrary_hull


@dataclass(frozen=True)
class SeedWindow:
    start: F
    stop: F                         # boundary included only as a limiting address
    seed_word: tuple[int, ...]
    basis: tuple[tuple[int, ...], ...]   # column basis of the marked direction
    index: int | None               # None means a singleton, whose direction is zero
    first_ineligible_index: int | None
    hull_calls: int
    grid_intervals: int


def _int_matrix(data):
    result = Matrix(data)
    if any(x.is_Integer is not True for x in result):
        raise ValueError("The mark must be integral")
    return result


def _strict_word(columns, slopes, time):
    values = [F(1, 2) + v * time for v in slopes]
    if any(value.denominator == 1 for value in values):
        raise ValueError("The seed must lie on a strict plateau")
    return tuple(sum(floor(value) * column[i] for value, column in zip(values, columns))
                 for i in range(len(columns[0])))


def _marked_direction(basis, mark):
    """Nonzero orbit of any vector is rationally full by the unary mark."""
    if not basis:
        return (), None
    dimension = mark.rows
    block = Matrix(basis).T
    blocks = [block]
    for _ in range(1, dimension):
        block = mark * block
        blocks.append(block)
    # The first generator and its orbit supply a polynomial-bit multiple
    # of the closed lattice index for the modular full-row-rank HNF.
    det_multiple = abs(int(Matrix.hstack(*(b.col(0) for b in blocks)).det()))
    if not det_multiple:
        raise ArithmeticError("A nonzero direction failed the irreducible-orbit check")
    hnf = hermite_normal_form(Matrix.hstack(*blocks), D=det_multiple)
    return (tuple(tuple(map(int, hnf.col(j))) for j in range(dimension)),
            abs(int(hnf.det())))


def maximal_seed_windows(columns, slopes, gram, mark, seed, cap, gamma):
    """Return (left, right), each anchored at seed with its farthest eligible cut.

    The cap is squared. An interval is eligible when its direction is zero
    or det(G)*index^2 >= (gamma^2*cap)^dimension. Unary marked semistability
    identifies this with the guaranteed least-normalized-determinant radius.
    Endpoints are strict and can be grid ticks themselves without generating
    an isolated tie word. The same physical seed_word represents both cosets.
    """
    columns = tuple(tuple(map(index, col)) for col in columns)
    slopes = tuple(map(index, slopes))
    if not columns or len(columns) != len(slopes) or not columns[0]:
        raise ValueError("Supply a nonempty matrix by columns and one slope per column")
    dimension = len(columns[0])
    if not (dimension & (dimension - 1) == 0) or any(len(c) != dimension for c in columns):
        raise ValueError("The marked ordinary dimension must be a power of two")
    if any(sum(v * c[i] for v, c in zip(slopes, columns)) for i in range(dimension)):
        raise ValueError("A periodic decoded trajectory requires M*v=0")
    seed, cap, gamma = F(seed), F(cap), F(gamma)
    if cap < 0 or gamma <= 1:
        raise ValueError("The squared cap must be nonnegative and gamma must exceed one")
    gram = Matrix(gram)
    mark = _int_matrix(mark)
    if gram.shape != (dimension, dimension) or mark.shape != gram.shape:
        raise ValueError("Gram and mark dimensions must match the decoded words")
    if any(x.is_Rational is not True for x in gram) or gram != gram.T:
        raise ValueError("The Gram must be symmetric and rational")
    if any(gram[:i, :i].det() <= 0 for i in range(1, dimension + 1)):
        raise ValueError("The Gram must be positive definite")
    if mark.T * gram * mark != gram or mark ** dimension != -eye(dimension):
        raise ValueError("The mark must preserve the Gram and satisfy J^N=-I")
    seed_word = _strict_word(columns, slopes, seed)
    grid = 2 * lcm(*(abs(v) for v in slopes if v))
    det_gram = F(gram.det())
    required = (gamma * gamma * cap) ** dimension

    def eligible(lattice_index):
        return lattice_index is None or det_gram * lattice_index**2 >= required

    def sweep(sign):
        # Increasing oriented time sign*t handles both sides by a single rule.
        start = sign * seed
        end = start + 1
        oriented_slopes = tuple(sign * v for v in slopes)
        first_tick = floor(grid * start) + 1
        ticks = max(0, ceil(grid * end) - first_tick)
        calls = 0

        def prefix(count):
            nonlocal calls
            calls += 1
            # Include the first 'count' potential jump ticks, stopping
            # strictly before the next one. Full period gets its actual end.
            endpoint = end if count == ticks else F(2 * (first_tick + count - 1) + 1, 2 * grid)
            hull = arbitrary_hull(columns, oriented_slopes, start, endpoint)
            if hull.representative != seed_word:
                raise ArithmeticError("The oriented strict seed changed the anchor")
            return _marked_direction(hull.basis, mark)

        full = prefix(ticks)
        if eligible(full[1]):
            return SeedWindow(seed, sign * end, seed_word, *full, None, calls, ticks)
        good, bad = 0, ticks
        good_hull = ((), None)   # no internal events before the first tick
        bad_index = full[1]
        while bad - good > 1:
            middle = (bad + good) // 2
            current = prefix(middle)
            if eligible(current[1]):
                good, good_hull = middle, current
            else:
                bad, bad_index = middle, current[1]
        boundary = F(first_tick + bad - 1, grid)
        return SeedWindow(seed, sign * boundary, seed_word, *good_hull, bad_index, calls, ticks)

    return sweep(-1), sweep(1)


def _physical(columns, slopes, time):
    """Independent direct coefficient rounding on an open plateau midpoint."""
    coefficients = [floor(F(v) * time + F(1, 2)) for v in slopes]
    return Matrix([sum(c[i] * x for c, x in zip(columns, coefficients))
                   for i in range(len(columns[0]))])


def _compare_exhaustive(columns, slopes, gram, mark, seed, cap, gamma):
    """Check each event against a literal orbit-closed prefix of plateau words."""
    windows = maximal_seed_windows(columns, slopes, gram, mark, seed, cap, gamma)
    n = gram.rows
    comparisons = 0
    for sign, answer in zip((-1, 1), windows):
        root = sign * seed
        end = root + 1
        events = {root, end}
        for v in map(abs, slopes):
            if not v:
                continue
            for k in range(floor(v * root) - 1, ceil(v * end) + 1):
                t = F(2 * k + 1, 2 * v)
                if root < t < end:
                    events.add(t)
        events = sorted(events)
        anchor = _physical(columns, slopes, seed)
        previous = zeros(n, 0)
        expected_stop = end
        expected_bad = None
        for left, right in zip(events, events[1:]):
            word = _physical(columns, slopes, sign * (left + right) / 2)
            direction = word - anchor
            orbit = []
            for _ in range(n):
                orbit.append(direction)
                direction = mark * direction
            enlarged = hermite_normal_form(Matrix.hstack(previous, *orbit))
            comparisons += 1
            if enlarged.cols:
                idx = abs(int(enlarged.det()))
                if F(gram.det()) * idx**2 < (gamma**2 * cap)**n:
                    expected_stop, expected_bad = left, idx
                    break
            previous = enlarged
        expected_basis = tuple(tuple(map(int, previous.col(i))) for i in range(previous.cols))
        assert answer.seed_word == tuple(anchor)
        assert (answer.stop, answer.basis, answer.first_ineligible_index) == (
            sign * expected_stop, expected_basis, expected_bad)
        assert answer.hull_calls <= 1 + max(0, answer.grid_intervals - 1).bit_length()
    return windows, comparisons


def _shift(n):
    j = zeros(n)
    j[0, n-1] = -1
    for i in range(1, n):
        j[i, i-1] = 1
    return j


def _controls():
    cols = ((-7, -2), (-1, -1), (2, 1))
    slopes = (1, 3, 5)
    gram, mark = eye(2), _shift(2)
    # (3,1) is not a winner. The left sweep includes (1,0) on the open
    # plateau (1/6,3/10); its marked direction has index five.
    answers, _ = _compare_exhaustive(cols, slopes, gram, mark, F(1, 3), F(1), F(3, 2))
    left, right = answers
    assert (left.stop, left.index, right.stop, right.index) == (F(1, 6), 5, F(7, 10), 40)
    winner = _physical(cols, slopes, F(1, 4))
    assert list(winner) == [1, 0] and (winner.T * gram * winner)[0] == 1
    hnf = Matrix(left.basis).T
    assert all(x.is_Integer for x in hnf.inv() * (winner - Matrix(left.seed_word)))
    print("Winning window: seed", left.start, left.seed_word, "| endpoints", left.stop, right.stop,
          "| indices", left.index, right.index, "| first ineligible", left.first_ineligible_index,
          right.first_ineligible_index, "| calls", left.hull_calls, right.hull_calls)

    # The index-five left child passes exact equality for this rational gate.
    tied, _ = _compare_exhaustive(cols, slopes, gram, mark, F(1, 3), F(16, 5), F(5, 4))
    assert tied[0].stop == F(1, 6) and tied[0].index == 5
    small, _ = _compare_exhaustive(cols, slopes, gram, mark, F(0), F(1, 4), F(3, 2))
    assert [w.stop for w in small] == [-1, 1] and all(w.hull_calls == 1 for w in small)
    singleton, _ = _compare_exhaustive(((1, 0), (-1, 0)), (0, 0), gram, mark, F(3), F(1), F(2))
    assert all(w.index is None and not w.basis for w in singleton)
    try:
        maximal_seed_windows(cols, slopes, gram, mark, F(1, 2), F(1), F(3, 2))
    except ValueError as error:
        assert "strict plateau" in str(error)
    else:
        raise AssertionError("An actual threshold seed was accepted")
    print("Equality, both full-period endpoints, constant trajectory and strict-seed rejection: passed")

    total = checks = 0
    for n in (2, 4):
        j = _shift(n)
        g = 5 * eye(n) + j + j.T
        for speeds in ((2, -3, 6, 9)[:n], (4, 5, -5, 7)[:n]):
            cs = (tuple(-v for v in speeds),) + tuple(
                tuple(int(a == b) for a in range(n)) for b in range(n))
            vs = (1, *speeds)
            for s in (F(-7, 11), F(0), F(2, 11)):
                for cap in (F(1, 2), F(2), F(5), F(17)):
                    outcomes, count = _compare_exhaustive(cs, vs, g, j, s, cap, F(4, 3))
                    total += len(outcomes)
                    checks += count
    print("Finite public grids:", total, "one-sided endpoints matched;", checks,
          "literal prefix-cap comparisons")
    scale = 1 << 97
    tall_cols = ((-7 * scale, -2 * scale), cols[1], cols[2])
    tall = maximal_seed_windows(tall_cols, (1, 3 * scale, 5 * scale), gram, mark,
                                F(1, 3 * scale), F(1), F(3, 2))
    assert tall[0].stop == F(1, 6 * scale) and tall[0].index == 5
    assert tall[1].stop == F(1, 2 * scale) and tall[1].index is None
    assert all(w.hull_calls <= 1 + (w.grid_intervals - 1).bit_length() for w in tall)
    print("Primitive tall ray: grid", 30 * scale, "| calls", *(w.hull_calls for w in tall),
          "| eligible indices", *(w.index for w in tall))


if __name__ == "__main__":
    _controls()
