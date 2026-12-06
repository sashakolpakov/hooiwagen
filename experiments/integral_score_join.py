"""Exact integral score-feature spans and a capped affine readout (python-flint)."""

from dataclasses import dataclass
from itertools import product
from math import comb, gcd, isqrt, prod

from flint import fmpz_mat

from joint_raw_target import brute_words


def hnf(rows):
    if not rows:
        return ()
    return tuple(tuple(map(int, row)) for row in fmpz_mat(rows).hnf().tolist() if any(row))


def intersection(left, right):
    if not left or not right:
        return ()
    stacked = [*left, *[tuple(-x for x in row) for row in right]]
    echelon, transform = fmpz_mat(stacked).hnf(transform=True)
    dependencies = [row[:len(left)] for row, image in zip(transform.tolist(), echelon.tolist())
                    if not any(image)]
    if not dependencies:
        return ()
    return hnf((fmpz_mat(dependencies) * fmpz_mat(left)).tolist())


def contains(basis, word):
    residual = list(word)
    for row in basis:
        j = next(i for i, v in enumerate(row) if v)
        coef, remainder = divmod(residual[j], row[j])
        if remainder:
            return False
        residual = [v-coef*w for v, w in zip(residual, row)]
    return not any(residual)


class Features:
    """Raw powers through d and the same powers times every residue indicator."""

    def __init__(self, degree, periods):
        if degree < 0 or any(m < 1 for m in periods):
            raise ValueError("nonnegative degree and positive periods required")
        self.periods = tuple(periods)
        self.width = degree + 1
        self.masks = []
        groups = 1
        for m in self.periods:
            self.masks.append(tuple(range(groups, groups+m)))
            groups += m
        self.size = self.width * groups

    def row(self, y):
        powers = [y**j for j in range(self.width)]
        values = powers.copy()
        for m in self.periods:
            for c in range(m):
                values.extend(powers if c == y % m else [0]*self.width)
        return tuple(values)

    def plus(self, a, b):
        w = self.width
        out = [0]*self.size

        def accumulate(to, x, y):
            for j in range(w):
                out[to*w+j] += sum(comb(j, k)*a[x*w+k]*b[y*w+j-k] for k in range(j+1))

        accumulate(0, 0, 0)
        for m, groups in zip(self.periods, self.masks):
            for i, x in enumerate(groups):
                for j, y in enumerate(groups):
                    accumulate(groups[(i+j) % m], x, y)
        return tuple(out)

    def reflect(self, row, t):
        w = self.width
        out = [0]*self.size

        def copy(to, src):
            for j in range(w):
                out[w*to+j] = sum(comb(j, k)*(-1)**k*t**(j-k)*row[w*src+k]
                                  for k in range(j+1))

        copy(0, 0)
        for m, groups in zip(self.periods, self.masks):
            for c, group in enumerate(groups):
                copy(groups[(t-c) % m], group)
        return tuple(out)


@dataclass(frozen=True)
class Cell:
    basis: tuple
    low: int
    high: int


def scores_cell(values, f):
    values = tuple(values)
    return Cell(hnf([f.row(y) for y in values]), min(values), max(values))


def plus_cells(a, b, f):
    basis = hnf([f.plus(x, y) for x in a.basis for y in b.basis])
    return Cell(basis, a.low+b.low, a.high+b.high)


def physical(weights, cap, f):
    """Exact energy and integer-score parity are graded before merging spans."""
    if len(weights) == 1:
        menus = {}
        for d in range(-isqrt(cap), isqrt(cap)+1):
            y = d*weights[0]
            menus.setdefault((d*d, y % 2), []).append(y)
        return {k: scores_cell(ys, f) for k, ys in menus.items()}
    left, right = physical(weights[::2], cap, f), physical(weights[1::2], cap, f)
    cells = {}
    for (a, parity), u in left.items():
        for (b, other), v in right.items():
            if a+b <= cap:
                cells.setdefault((a+b, (parity+other) % 2), []).append(plus_cells(u, v, f))
    return {k: Cell(hnf([r for c in state for r in c.basis]), min(c.low for c in state),
                    max(c.high for c in state)) for k, state in cells.items()}


def binary_basis(words):
    pivots = {}
    for v in words:
        while v:
            j = v.bit_length()-1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return tuple(pivots.values())


def merge(a, m, b, n):
    """Generalized CRT, using first modulus zero to denote an exact integer."""
    if not m:
        return (a, 0) if (a-b) % n == 0 else None
    g = gcd(m, n)
    if (b-a) % g:
        return None
    k = n//g
    t = ((b-a)//g)*pow(m//g, -1, k) % k if k > 1 else 0
    return (a+m*t) % (m*k), m*k


def lift_class(cls, low, high, limit):
    if cls is None:
        return ()
    a, m = cls
    if not m:
        if not low <= a <= high:
            return ()
        return (a,) if limit >= 1 else None
    first = low + (a-low) % m
    count = max(0, (high-first)//m + 1)
    return None if count > limit else range(first, high+1, m)


def price(left, right, t, f, known=(0, 1), rank_cap=12, lift_cap=1):
    """Name candidate scores; None denotes a declared rank or lift cap failure."""
    if min(rank_cap, lift_cap) < 0 or known[1] < 1:
        raise ValueError("invalid readout limits or congruence")
    low, high = max(left.low, t-right.high), min(left.high, t-right.low)
    if low > high:
        return set(), {"range_empty": True}, ()
    joint = intersection(left.basis, hnf([f.reflect(y, t) for y in right.basis]))
    # In row HNF the first column is (g,0,...,0); odd g need not equal one.
    g = joint[0][0] if joint else 0
    report = {"rank": len(joint), "constant_gcd": g}
    if g != 1:
        return set(), report, joint
    origin, steps = joint[0], joint[1:]
    stride = (origin[1], gcd(*(r[1] for r in steps))) if f.width >= 2 else (0, 1)
    domain = merge(*stride, *known)
    if domain is None:
        return set(), report, joint
    indices = [c*f.width for groups in f.masks for c in groups]

    def pack(row):
        return sum((row[c] % 2) << j for j, c in enumerate(indices))

    directions = binary_basis(pack(r) for r in steps)
    report["binary_rank"] = len(directions)
    if len(directions) > rank_cap:
        return None, report, joint
    answers = set()
    report["interval_lifts"] = 0
    origin_bits = pack(origin)
    for mask in range(1 << len(directions)):
        word = origin_bits
        for j, direction in enumerate(directions):
            if mask & (1 << j):
                word ^= direction
        congruence = domain
        for m in f.periods:
            pattern = word & ((1 << m)-1)
            if pattern.bit_count() != 1:
                congruence = None
                break
            congruence = merge(*congruence, pattern.bit_length()-1, m)
            if congruence is None:
                break
            word >>= m
        candidates = lift_class(congruence, low, high, lift_cap)
        if candidates is None:
            report["lift_overflow"] = True
            return None, report, joint
        report["interval_lifts"] += len(candidates)
        answers.update(y for y in candidates if contains(joint, f.row(y)))
    return answers, report, joint


def parity_control():
    f = Features(0, (2, 3, 5))
    sides = [[x for x in range(30)
              if all(x % m <= 1 for m in f.periods) and sum(x % m for m in f.periods) % 2 == parity]
             for parity in (0, 1)]
    left = scores_cell(sides[0], f)
    right = scores_cell([-x for x in sides[1]], f)
    for j in range(70):
        shift = 30*(1 << j)
        left = plus_cells(left, scores_cell([0, shift], f), f)
        right = plus_cells(right, scores_cell([0, -shift], f), f)
    keys, info, joint = price(left, right, 0, f, rank_cap=0, lift_cap=0)
    assert keys == set() and info == {"rank": 4, "constant_gcd": 2}
    assert len(left.basis) == len(right.basis) == len(joint)
    print("parity cube: distinct scores per side", 4*(1 << 70), info)


def rational_control(joint, f, low, high):
    """Degree-zero control, with at most one CRT lift per tuple in the fixture."""
    assert f.width == 1 and prod(f.periods) >= high-low+1
    null, rank = fmpz_mat(joint).nullspace()
    equations = null.transpose().tolist()[:rank]
    feasible = set()
    for residues in product(*(range(m) for m in f.periods)):
        cls = (1, 2)
        for r, m in zip(residues, f.periods):
            cls = merge(*cls, r, m)
            if cls is None:
                break
        for y in lift_class(cls, low, high, 1):
            row = f.row(y)
            if all(not sum(x*c for x, c in zip(row, eq)) for eq in equations):
                feasible.add(y)
    return feasible


def native_replay():
    n, p, omega = 8, 241, 111
    assert pow(omega, n, p) == p-1
    weights = tuple((pow(omega, j, p)+p//2) % p-p//2 for j in range(n))
    f = Features(0, (5, 7, 11))
    left = physical(weights[::2], 2, f)[2, 1]
    right = physical(weights[1::2], 3, f)[3, 1]
    keys, info, joint = price(left, right, 0, f, known=(1, 2), rank_cap=4, lift_cap=1)
    lo, hi = max(left.low, -right.high), min(left.high, -right.low)
    rational = rational_control(joint, f, lo, hi)
    print("native n=8 p=241: rational", sorted(rational), "integer", sorted(keys), info)
    assert rational == {-9, -7, 7, 9} and keys == {-9, 9}
    assert info["binary_rank"] == 4
    assert price(left, right, 0, f, known=(1, 2), rank_cap=0)[0] is None
    witness = None
    for y in sorted(keys):
        x = next(word for word in brute_words(4, 2) if sum(v*v for v in word) == 2
                 and sum(v*w for v, w in zip(word, weights[::2])) == y)
        z = next(word for word in brute_words(4, 3) if sum(v*v for v in word) == 3
                 and sum(v*w for v, w in zip(word, weights[1::2])) == -y)
        witness = tuple(v for pair in zip(x, z) for v in pair)
        assert sum(v*w for v, w in zip(witness, weights)) == 0
    minima = min(sum(v*v for v in word) for word in brute_words(n, 5) if any(word)
                 and sum(v*w for v, w in zip(word, weights)) % p == 0)
    assert minima == 5
    print("original minimum", minima, "witness", witness)


def transfer_checks():
    f = Features(2, (2, 3))
    cells = physical((7, -5, 0, 3), 5, f)
    exact = {}
    for w in brute_words(4, 5):
        score = sum(x*y for x, y in zip(w, (7,-5,0,3)))
        exact.setdefault((sum(v*v for v in w), score % 2), []).append(f.row(score))
    assert set(cells) == set(exact)
    for k, rows in exact.items():
        assert cells[k].basis == hnf(rows)
    for a, b in product(range(-4, 5), repeat=2):
        assert f.reflect(f.row(a), b) == f.row(b-a)
        assert f.plus(f.row(a), f.row(b)) == f.row(a+b)
    # A fixed raw coordinate gives a named score with zero stride.
    small = Features(1, ())
    keys, info, _ = price(scores_cell([2], small), scores_cell([3], small), 5, small,
                           rank_cap=0, lift_cap=1)
    assert keys == {2} and info["binary_rank"] == 0
    odd_index = intersection(((1, 0), (0, 3)), ((1, 1), (0, 3)))
    assert odd_index[0][0] == 3
    # Check the integral intersection and its score readout against both input
    # lattices at every integer in these small ranges, independently of its basis.
    l = physical((7, -5), 3, f)
    r = physical((0, 3), 3, f)
    for (_, parity), a in l.items():
        for (_, rhs_parity), b in r.items():
            for t in range(-4, 5):
                if (parity+rhs_parity-t) % 2:
                    continue
                low, high = max(a.low, t-b.high), min(a.high, t-b.low)
                expected = {y for y in range(low, high+1) if y % 2 == parity
                            and contains(a.basis, f.row(y)) and contains(b.basis, f.row(t-y))}
                got, _, _ = price(a, b, t, f, known=(parity, 2), rank_cap=8, lift_cap=32)
                assert got == expected


if __name__ == "__main__":
    transfer_checks()
    parity_control()
    native_replay()
