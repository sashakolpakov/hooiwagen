"""Read native child vectors from integral modules of first and second moments.

A None result means that a declared defect or assignment cap was exceeded.
No common raw score is used as a search parameter.
"""

from dataclasses import dataclass
from itertools import combinations_with_replacement, product
from math import isqrt, prod

from flint import fmpq_mat, fmpz_mat

from conductor_physical_section import Cell, physical_section
from integral_score_join import Features, contains, hnf


@dataclass(frozen=True)
class Moments:
    dimension: int
    pairs: tuple

    @classmethod
    def build(cls, dimension):
        return cls(dimension, tuple(combinations_with_replacement(range(dimension), 2)))

    def payload(self, x):
        return tuple(x) + tuple(x[i] * x[j] for i, j in self.pairs)

    def plus(self, features, left, right):
        f = features.size
        z = f + self.dimension
        c, d = left[0], right[0]
        x, y = left[f:z], right[f:z]
        linear = tuple(d * a + c * b for a, b in zip(x, y))
        quad = tuple(d * a + c * b + x[i] * y[j] + x[j] * y[i]
                     for (i, j), a, b in zip(self.pairs, left[z:], right[z:]))
        return features.plus(left[:f], right[:f]) + linear + quad


def child_tables(weights, sites, budget, features, moments):
    """Exact HNF transfer. Terminal payload coordinates are local to this child."""
    if len(sites) == 1:
        i = sites[0]
        entries = {}
        for d in range(-isqrt(budget), isqrt(budget) + 1):
            y = d * weights[i]
            x = tuple(d if i == j else 0 for j in range(moments.dimension))
            entries.setdefault((d*d, y % 2), []).append((y, features.row(y) + moments.payload(x)))
        return {key: Cell(hnf([r for _, r in group]),
                          min(y for y, _ in group), max(y for y, _ in group))
                for key, group in entries.items()}

    left = child_tables(weights, sites[::2], budget, features, moments)
    right = child_tables(weights, sites[1::2], budget, features, moments)
    entries, span = {}, {}
    for (e, par), a in left.items():
        for (g, other), b in right.items():
            if e + g > budget:
                continue
            key = (e + g, (par + other) % 2)
            vals = entries.setdefault(key, [])
            vals.extend(moments.plus(features, u, v) for u, v in product(a.rows, b.rows))
            low, high = a.low + b.low, a.high + b.high
            if key in span:
                low, high = min(low, span[key][0]), max(high, span[key][1])
            span[key] = (low, high)
    return {key: Cell(hnf(rows), *span[key]) for key, rows in entries.items()}


def joint_section(left, right, target, features, moments):
    # Place the children in disjoint payload coordinates before the fiber product.
    f = features.size
    size = moments.dimension + len(moments.pairs)
    zeros = (0,) * size
    padded_left = Cell(tuple(x + zeros for x in left.rows), left.low, left.high)
    padded_right = Cell(tuple(x[:f] + zeros + x[f:] for x in right.rows), right.low, right.high)
    joint = physical_section(padded_left, padded_right, target, features)
    blocks = tuple(hnf([(row[0],) + row[1+offset:1+offset+size] for row in joint])
                   for offset in (0, size))
    linear_rank = -1
    if joint and joint[0][0] == 1:
        m = moments.dimension
        linear_rank = fmpz_mat([row[:m+1] + row[1+size:1+size+m] for row in joint]).rank() - 1
    return blocks, linear_rank


def consistent_with_one(equations, ncols):
    """Does the homogeneous system admit a solution having first coordinate one?"""
    matrix = fmpq_mat(equations)
    rest = fmpq_mat(len(equations), ncols - 1, [v for row in equations for v in row[1:]])
    return matrix.rank() == rest.rank()


def eigen_words(rows, grade, moments, defect_cap, assignment_cap):
    if grade < 0 or min(defect_cap, assignment_cap) < 0:
        raise ValueError("nonnegative grade and caps required")
    if not rows or rows[0][0] != 1:
        return (), {"empty_constant": True}

    m = moments.dimension
    pivots = [next(i for i, value in enumerate(row) if value) for row in rows]
    linear = [i for i in pivots if i <= m]
    extra = [i for i in pivots if i > m]
    r = len(linear)
    report = {"affine_rank": r - 1, "quadratic_defect": len(extra)}
    if len(extra) > defect_cap:
        return None, report
    alphabets = []
    for j in extra:
        a, b = moments.pairs[j - m - 1]
        if a == b:
            alphabets.append(tuple(t*t for t in range(isqrt(grade) + 1)))
        else:
            alphabets.append(range(-(grade // 2), grade // 2 + 1))
    report["assignments"] = prod(len(a) for a in alphabets)
    if report["assignments"] > assignment_cap:
        return None, report

    # Each column of the whole section is a rational combination of pivot columns.
    pivot_matrix = fmpq_mat([[row[j] for j in pivots] for row in rows])
    conversion = (pivot_matrix.inv() * fmpq_mat(rows)).tolist()
    quad_index = {pair: m + 1 + j for j, pair in enumerate(moments.pairs)}
    answers = set()
    for assigned in product(*alphabets):
        prefixes = [((), [])]
        for i in range(m):
            # An actual vector s=(1, selected x_j) satisfies A s = x_i s.
            indices = [i + 1 if j == 0 else quad_index[tuple(sorted((i, j-1)))]
                       for j in linear]
            matrix = []
            for col in indices:
                row = [conversion[j][col] for j in range(r)]
                row[0] += sum(z * conversion[r+t][col] for t, z in enumerate(assigned))
                matrix.append(row)
            poly = fmpq_mat(matrix).charpoly()
            vals = [int(v) for v, _ in poly.roots() if v.q == 1 and v*v <= grade]
            successors = []
            for value in vals:
                equations = [row.copy() for row in matrix]
                for j in range(r):
                    equations[j][j] -= value
                for x, old in prefixes:
                    constraints = old + equations
                    if consistent_with_one(constraints, r):
                        successors.append((x + (value,), constraints))
            prefixes = successors
            if not prefixes:
                break
        for x, _ in prefixes:
            full = (1,) + moments.payload(x)
            if (sum(v*v for v in x) == grade and all(full[j] == z for j, z in zip(extra, assigned))
                    and contains(rows, full)):
                answers.add(x)
    return tuple(sorted(answers)), report


def actual_join(left, right, weights, target, parity):
    keys = {}
    for y in right:
        score = sum(v*w for v, w in zip(y, weights[1::2]))
        keys.setdefault(target - score, []).append(y)
    answers = set()
    for x in left:
        score = sum(v*w for v, w in zip(x, weights[::2]))
        if score % 2 != parity:
            continue
        for y in keys.get(score, []):
            answers.add(tuple(z for pair in zip(x, y) for z in pair))
    return answers


def query(left, right, weights, target, parity, a, b, features, moments,
          defect_cap, assignment_cap):
    """Return verified words and whether the named grade/carry branch is exhausted."""
    blocks, _ = joint_section(left, right, target, features, moments)
    lx, _ = eigen_words(blocks[0], a, moments, defect_cap, assignment_cap)
    rx, _ = eigen_words(blocks[1], b, moments, defect_cap, assignment_cap)
    if lx == () or rx == ():
        return set(), True
    if lx is not None and rx is not None:
        return actual_join(lx, rx, weights, target, parity), True
    if lx is None and rx is None:
        return set(), False

    # Feed each fully recovered child word's score to the opposite marginal.
    # Equal scores share the same new fiber-product computation.
    known_left = lx is not None
    known = lx if known_left else rx
    side = 0 if known_left else 1
    groups = {}
    for x in known:
        score = sum(v*w for v, w in zip(x, weights[side::2]))
        if (score if known_left else target - score) % 2 == parity:
            groups.setdefault(score, []).append(x)
    zeros = (0,) * (moments.dimension + len(moments.pairs))
    hits, complete = set(), True
    for score, words in groups.items():
        fixed = Cell((features.row(score) + zeros,), score, score)
        ls, rs = (fixed, right) if known_left else (left, fixed)
        refined, _ = joint_section(ls, rs, target, features, moments)
        other, _ = eigen_words(refined[1-side], b if known_left else a, moments,
                               defect_cap, assignment_cap)
        if other is None:
            complete = False
            continue
        x, y = (words, other) if known_left else (other, words)
        hits.update(actual_join(x, y, weights, target, parity))
    return hits, complete


def audit():
    from native_coarse_interval import brute_words
    cases = [
        (113, 35, (5, 7), 1, 3, -113, 0, 5, (1, 1)),
        (241, 111, (5, 7, 11), 0, 3, -241, 0, 3, (0, 0)),
    ]
    for p, root, periods, degree, grade, target, parity, expected_rank, defects in cases:
        n, budget = 8, 5
        assert pow(root, n, p) == p - 1
        weights = tuple((pow(root, j, p) + p//2) % p - p//2 for j in range(n))
        moments = Moments.build(n // 2)
        features = Features(degree, periods)
        tables = [child_tables(weights[half::2], tuple(range(n//2)), budget, features, moments)
                  for half in (0, 1)]
        # Exhaustive audit only. The constructor used no physical lists.
        for half, states in enumerate(tables):
            direct = {}
            for e in range(budget + 1):
                for x in brute_words(n//2, e, True):
                    y = sum(a*b for a, b in zip(x, weights[half::2]))
                    direct.setdefault((e, y % 2), []).append(features.row(y) + moments.payload(x))
            assert states.keys() == direct.keys()
            assert all(cell.rows == hnf(direct[key]) for key, cell in states.items())

        left = tables[0][grade, parity]
        right = tables[1][budget-grade, (target-parity) % 2]
        blocks, rank = joint_section(left, right, target, features, moments)
        lists = []
        for block, e, defect in zip(blocks, (grade, budget-grade), defects):
            words, report = eigen_words(block, e, moments, defect, 3)
            assert words is not None and report["quadratic_defect"] == defect
            if defect:
                assert eigen_words(block, e, moments, 0, 3)[0] is None
                assert eigen_words(block, e, moments, 1, 1)[0] is None
            lists.append(words)
            print("p", p, "child grade", e, report, "words", len(words))
        joined = actual_join(*lists, weights, target, parity)
        full = []
        for b in range(1, budget+1):
            native = [x for x in brute_words(n, b, True)
                      if sum(a*w for a, w in zip(x, weights)) % p == 0]
            full.append(native)
        true = {tuple(x) for x in full[-1] if sum(v*v for v in x[::2]) == grade
                and sum(v*w for v, w in zip(x, weights)) == target
                and sum(v*w for v, w in zip(x[::2], weights[::2])) % 2 == parity}
        assert rank == expected_rank and joined == true and len(joined) == 1
        assert not any(full[:-1])
        print("p", p, "joint physical rank", rank, "first-shell pair", sorted(joined))

        if p == 113:
            obtained = [set() for _ in range(budget + 1)]
            unresolved = [0] * (budget + 1)
            for (a, u), ls in tables[0].items():
                for (b, v), rs in tables[1].items():
                    if not 1 <= a + b <= budget:
                        continue
                    low, high = ls.low + rs.low, ls.high + rs.high
                    for t in range(low + (-low) % p, high + 1, p):
                        if (u + v - t) % 2:
                            continue
                        words, done = query(ls, rs, weights, t, u, a, b,
                                            features, moments, 2, 25)
                        obtained[a+b].update(words)
                        unresolved[a+b] += int(not done)
            assert all(got <= {tuple(x) for x in expected}
                       for got, expected in zip(obtained[1:], full))
            assert not any(unresolved[1:budget]) and obtained[budget]
            print("p 113 all carries, splits and parities; defect cap 2:",
                  [len(v) for v in obtained[1:]], "unresolved", unresolved[1:])


if __name__ == "__main__":
    audit()
