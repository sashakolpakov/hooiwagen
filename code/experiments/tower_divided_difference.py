"""Two finite-field divided-difference pencil replays. Requires python-flint."""

from dataclasses import dataclass
from math import isqrt

from flint import nmod_mat, nmod_poly


@dataclass(frozen=True)
class Point:
    key: int
    constant: int
    linear: int
    word: tuple = ()

    def value(self, slope, prime):
        if slope is None:
            return self.linear % prime
        return (self.constant + slope * self.linear) % prime


def entry(row, column, slope, prime, *, complete=False):
    if row.key == column.key:
        if not complete:
            raise ValueError("minor includes an equal-key entry")
        return 0
    numerator = row.value(slope, prime) - column.value(slope, prime)
    return numerator * pow(row.key - column.key, -1, prime) % prime


def matrix(rows, columns, slope, prime, *, complete=False):
    return nmod_mat(
        [[entry(row, column, slope, prime, complete=complete)
          for column in columns] for row in rows], prime
    )


def independent_columns(mat):
    echelon, rank = mat.rref()
    return [next(j for j in range(mat.ncols()) if echelon[i, j])
            for i in range(rank)]


def overflow_minor(rows, columns, cap, prime, slope=0, stats=None):
    """Find a foreign-only nonsingular minor. Failure is inconclusive."""
    size = cap + 1
    if min(len(rows), len(columns)) < size:
        return None
    # At the native pilot, nonzero row marks are the useful rows.
    ordered = sorted(rows, key=lambda row: row.value(slope, prime) == 0)
    for start in range(0, len(rows) - size + 1, size):
        trial = ordered[start:start + size]
        excluded_keys = {row.key for row in trial}
        foreign = [c for c in columns if c.key not in excluded_keys]
        if stats is not None:
            stats["foreign_block_key_tests"] += len(columns)
        if len(foreign) < size:
            continue
        mat = matrix(trial, foreign, slope, prime)
        if stats is not None:
            stats["foreign_rank_tests"] += 1
            stats["foreign_rank_entries"] += size * len(foreign)
        pivots = independent_columns(mat)
        if len(pivots) == size:
            selected = [foreign[i] for i in pivots]
            return trial, selected
    return None


def candidate_slopes(minor, prime):
    """Interpolate the homogeneous minor in the finite chart and factor once."""
    rows, columns = minor
    degree = len(rows)
    if degree >= prime:
        raise ValueError("interpolation needs more field elements than degree")
    variable = nmod_poly([0, 1], prime)
    polynomial = nmod_poly([], prime)
    for i in range(degree + 1):
        value = int(matrix(rows, columns, i, prime).det())
        basis = nmod_poly([1], prime)
        denominator = 1
        for j in range(degree + 1):
            if i != j:
                basis *= variable - j
                denominator = denominator * (i - j) % prime
        polynomial += basis * (value * pow(denominator, -1, prime) % prime)
    if polynomial.degree() < 0:
        raise ValueError("expected a nonzero minor polynomial")
    roots = sorted(int(root) for root, _ in polynomial.roots())
    if polynomial.degree() < degree:
        roots.append(None)  # projective infinity, i.e. the linear pilot alone
    return roots, polynomial


def shell(dimension, budget):
    if dimension == 0:
        if budget == 0:
            yield ()
        return
    radius = isqrt(budget)
    for digit in range(-radius, radius + 1):
        for rest in shell(dimension - 1, budget - digit * digit):
            yield (digit,) + rest


def evaluation(word, base, prime):
    value = 0
    for digit in reversed(word):
        value = (base * value + digit) % prime
    return value


def signed_axis_pilot(points, start):
    # The sum and difference of an adjacent physical digit pair.
    return [
        Point(p.key, p.word[start] + p.word[start + 1],
              p.word[start] - p.word[start + 1], p.word)
        for p in points
    ]


def interleave(left, right):
    return tuple(z for pair in zip(left, right) for z in pair)


def native_replay(n, prime, omega, axis_budget):
    # The two runs price the support size of a literal coordinate at energy
    # one or two in a half. Neither rank cap uses a witness or its coordinates.
    cap = sum(word[0] != 0 for word in shell(n // 2, axis_budget))
    assert pow(omega, n, prime) == prime - 1
    radius = 1
    while (2*radius+1)**n <= prime:
        radius += 1
    # Two words in this integer box have the same prime evaluation.
    ceiling = 4 * radius**2 * n
    left, right = [], []
    stats = dict(half_words_generated=0, charts=0, foreign_block_key_tests=0, foreign_rank_tests=0,
                 foreign_rank_entries=0, minors=0, determinant_probes=0,
                 candidate_checks=0, small_row_completions=0, named_keys=0,
                 child_key_comparisons=0)
    winners = set()
    first = None
    for budget in range(1, ceiling + 1):
        while len(left) <= budget:
            left_shell, right_shell = [], []
            for word in shell(n // 2, len(left)):
                key = evaluation(word, omega * omega, prime)
                left_shell.append(Point(key, 0, 0, word))
                right_shell.append(Point(-omega * key % prime, 0, 0, word))
                stats["half_words_generated"] += 1
            left.append(left_shell)
            right.append(right_shell)
        for e in range(budget + 1):
            sides = [(left[e], right[budget - e], False),
                     (right[budget - e], left[e], True)]
            for marked, other, swapped in sides:
                for j in range(0, n // 2, 2):
                    stats["charts"] += 1
                    rows = signed_axis_pilot(marked, j)
                    minor = overflow_minor(rows, other, cap, prime, stats=stats)
                    if minor is None:
                        continue
                    stats["minors"] += 1
                    slopes, polynomial = candidate_slopes(minor, prime)
                    stats["determinant_probes"] += cap + 2
                    for slope in slopes:
                        stats["candidate_checks"] += 1
                        active_rows = [r for r in rows if r.value(slope, prime)]
                        # The zero completion is supported on just these rows.
                        # This sufficient test can skip other low-rank completions.
                        if not 0 < len(active_rows) <= cap:
                            continue
                        stats["small_row_completions"] += 1
                        for row in active_rows:
                            stats["named_keys"] += 1
                            for col in other:
                                stats["child_key_comparisons"] += 1
                                if col.key != row.key:
                                    continue
                                assert row.value(slope, prime) != col.value(slope, prime)
                                word = (interleave(col.word, row.word) if swapped
                                        else interleave(row.word, col.word))
                                assert evaluation(word, omega, prime) == 0
                                assert sum(z*z for z in word) == budget
                                winners.add(word)
                                if first is None:
                                    endpoint_ranks = [
                                        matrix(rows, other, t, prime, complete=True).rank()
                                        for t in (0, None, slope)
                                    ]
                                    # Independent endpoint audit once a marked
                                    # physical word has already been found.
                                    present = {r.key for r in rows}
                                    audit_block = [c for c in other if c.key not in present]
                                    foreign_endpoint_ranks = [
                                        matrix(rows, audit_block, t, prime).rank()
                                        for t in (0, None)
                                    ]
                                    assert all(r > cap for r in foreign_endpoint_ranks)
                                    assert endpoint_ranks[-1] <= cap
                                    first = (budget, e, swapped, j, list(map(int, polynomial)),
                                             slopes, foreign_endpoint_ranks, endpoint_ranks, word)
        if winners:
            break
    assert first is not None
    best = first[0]
    # Independent full-coordinate audit. No half-key or pilot is used.
    by_energy = [set() for _ in range(best + 1)]
    ball_count = 0
    nodes = 0
    stack = [((), 0)]
    while stack:
        word, cost = stack.pop()
        nodes += 1
        if len(word) == n:
            if cost:
                ball_count += 1
                if evaluation(word, omega, prime) == 0:
                    by_energy[cost].add(word)
        else:
            radius = isqrt(best - cost)
            stack.extend((word + (z,), cost + z*z) for z in range(-radius, radius+1))
    assert all(not level for level in by_energy[:best])
    assert winners == by_energy[best]
    min_supports = [min(sum(bool(z) for z in word[side::2]) for word in winners)
                    for side in (0, 1)]
    print("Native input", (n, prime, omega), "rank cap", cap, "energy ceiling", ceiling)
    print("First chart (energy, even energy, marked odd side, pair start, "
          "minor coefficients ascending, candidates, foreign ranks at 0/infinity, "
          "zero-completion ranks at "
          "0/infinity/winner, physical word)", first)
    print("Work through the first occupied energy", stats)
    print("Independent ball nodes", nodes, "nonzero ball words", ball_count,
          "minimum", best, "all native minimizers", len(winners),
          "least support in each half across minima", min_supports)


def wide_replay():
    # This is an engineered algebraic example, separate from the native audit.
    # The learner receives the two concrete readings and their keys only.
    prime = 2**31 - 1
    cap = 3
    shared_key = 31
    hidden = 13

    def make_point(key, marked):
        high = pow(key, 31, prime)
        return Point(key, (key**2 + hidden * high + marked) % prime,
                     (key - high) % prime)

    rows = [make_point(key, int(key == shared_key)) for key in range(1, 65)]
    columns = [make_point(key, 0) for key in [shared_key, *range(501, 581)]]
    minor = overflow_minor(rows, columns, cap, prime)
    assert minor is not None
    slopes, polynomial = candidate_slopes(minor, prime)
    assert hidden in slopes
    # This 63 x 80 block consists entirely of specified foreign entries.
    foreign_rows = [r for r in rows if r.key != shared_key]
    foreign_columns = [c for c in columns if c.key != shared_key]
    endpoint_ranks = [matrix(foreign_rows, foreign_columns, z, prime).rank()
                      for z in (0, None)]
    assert endpoint_ranks == [31, 31]
    accepted = []
    for slope in slopes:
        if matrix(rows, columns, slope, prime, complete=True).rank() <= cap:
            accepted.append(slope)
    assert accepted == [hidden]

    # Independent formula on the accepted slope: x+y+hidden plus one row.
    for r in rows:
        for c in columns:
            if r.key == c.key:
                continue
            value = r.key + c.key + hidden
            if r.key == shared_key:
                value += pow(r.key - c.key, -1, prime)
            assert value % prime == entry(r, c, hidden, prime)
    marked_pairs = [(r.key, c.key) for r in rows for c in columns
                    if r.key == c.key and r.value(hidden, prime) != c.value(hidden, prime)]
    assert marked_pairs == [(shared_key, shared_key)]

    # Every other finite slope has an unmarked foreign block of rank 31.
    # The degree-31 leading term is nonzero. Its divided difference has
    # coefficient matrix nonsingular on its anti-diagonal in the degree-30
    # monomial bases. Each side has at least 31 distinct evaluation keys.
    print("Constructed wide input", (len(rows), len(columns)), "prime", prime,
          "foreign rectangle", (len(foreign_rows), len(foreign_columns)),
          "endpoint foreign ranks", endpoint_ranks)
    print("Minor order", cap + 1, "determinant probes", cap + 2,
          "coefficients ascending", list(map(int, polynomial)),
          "factored candidates", slopes, "accepted", accepted,
          "completion rank", matrix(rows, columns, hidden, prime, complete=True).rank(),
          "marked equal-key pair", marked_pairs)


if __name__ == "__main__":
    native_replay(8, 337, 191, axis_budget=1)
    native_replay(8, 3217, 279, axis_budget=2)
    wide_replay()
