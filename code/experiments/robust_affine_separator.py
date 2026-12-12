"""Recover and verify a periodic rational flat mixture with at most k exceptions."""

from collections import Counter
from random import Random

from affine_separator_compression import (
    Priced,
    canonical,
    orthogonal,
    parity,
    reduce_row,
    span,
)
from quadratic_carry_readout import affine_space, lift


class WindowOracle:
    def __init__(self, data):
        self.data = data
        self.d = data.d
        self.bound = sum(abs(w) for w in data.terms.values())
        self.points = {}
        self.other = []
        self.queries = 0
        for (flat, char), weight in data.squared.items():
            if len(flat) == self.d:
                x, _ = affine_space(self.d, flat)
                self.points[x] = weight * (-1 if parity(char & x) else 1)
            else:
                self.other.append((flat, char, weight))

    def value(self, x):
        return self.data.value(x)

    def mass(self, window):
        self.queries += 1
        total = sum(v for x, v in self.points.items() if all(parity(a & x) == b for a, b in window))
        for flat, char, w in self.other:
            hit = canonical(flat + tuple(window))
            if hit is None:
                continue
            c, s = reduce_row(char, 0, hit)
            if not c:
                total += w * (1 << (self.d - len(hit))) * (-1 if s else 1)
        assert total >= 0
        return total


class Erased:
    def __init__(self, base):
        self.base, self.d = base, base.d
        self.removed = {}
        self.bound = base.bound

    def value(self, x):
        return 0 if x in self.removed else self.base.value(x)

    def mass(self, window):
        value = self.base.mass(window) - sum(
            w * w for x, w in self.removed.items() if all(parity(x & a) == b for a, b in window)
        )
        assert value >= 0
        return value


def point(oracle, window):
    eqs = list(window)
    x = 0
    for j in range(oracle.d):
        b = int(not oracle.mass(eqs + [(1 << j, 0)]))
        x |= b << j
        eqs.append((1 << j, b))
    assert oracle.value(x)
    return x


def affine_basis(oracle):
    if not oracle.mass(()):
        return []
    first = 0 if oracle.value(0) else point(oracle, ())
    actual = [first]
    dirs = []
    for i in range(oracle.d):
        if oracle.value(first ^ (1 << i)):
            dirs.append(1 << i)
            actual.append(first ^ (1 << i))
    while len(dirs) < oracle.d:
        for u in orthogonal(oracle.d, dirs):
            outside = ((u, 1 ^ parity(u & first)),)
            if oracle.mass(outside):
                nxt = point(oracle, outside)
                actual.append(nxt)
                dirs = span([*dirs, nxt ^ first])
                break
        else:
            break
    return actual


def bounded(oracle, limit):
    """Return the exact list, or None once size above limit is certified."""
    if oracle.mass(()) > limit * oracle.bound**2:
        return None
    result = {}
    stack = [(0, ())]
    while stack:
        x, eqs = stack.pop()
        if not oracle.mass(eqs):
            continue
        i = len(eqs)
        if i == oracle.d:
            result[x] = oracle.value(x)
            if len(result) > limit:
                return None
        else:
            stack.append((x | (1 << i), eqs + ((1 << i, 1),)))
            stack.append((x, eqs + ((1 << i, 0),)))
    return result


def difference(data, shift):
    terms = []
    for (flat, c), w in data.terms.items():
        moved = tuple((u, b ^ parity(shift & u)) for u, b in flat)
        terms.extend([(-w, flat, c), ((-w if parity(shift & c) else w), moved, c)])
    return Priced(data.d, terms)


def coset_flat(d, start, dirs):
    return tuple((a, parity(a & start)) for a in orthogonal(d, dirs))


def solve(data, k, g):
    if min(k, g) < 0:
        raise ValueError("Bounds must be nonnegative")
    original = WindowOracle(data)
    small = bounded(original, 4 * (k + 1) * (data.d + 1) * (1 << g) + k)
    if small is not None:
        return ("sparse", small), {}
    rest = Erased(original)
    hull_dims = []
    for iteration in range(k + 1):
        points = affine_basis(rest)
        if not points:
            return None, {}
        origin = points[0]
        dirs = span(x ^ origin for x in points[1:])
        hull_dims.append(len(dirs))
        if iteration < k:
            for x in points:
                rest.removed[x] = original.value(x)
    inside = data.restriction(origin, dirs)
    reps = [0]
    periods = []
    tests = 0
    diff_queries = 0
    for i in range(len(dirs)):
        for r in reps:
            step = r ^ (1 << i)
            oracle = WindowOracle(difference(inside, step))
            test = bounded(oracle, 2 * k)
            diff_queries += oracle.queries
            tests += 1
            if test is not None:
                periods.append(step)
                break
        else:
            if len(reps) == 1 << g:
                return None, {}
            reps += [r ^ (1 << i) for r in reps]
    if (1 << len(periods)) < 2 * k + 1:
        return None, {}
    actual_dirs = [lift(0, dirs, v) for v in periods]
    terms = []
    for r in reps:
        values = Counter(inside.value(lift(r, periods, j)) for j in range(2 * k + 1))
        w, multiplicity = values.most_common(1)[0]
        if multiplicity <= k:
            return None, {}
        if w:
            terms.append((w, coset_flat(data.d, lift(origin, dirs, r), actual_dirs), 0))
    bg = Priced(data.d, terms)
    error_data = Priced(
        data.d,
        [(w, flat, c) for (flat, c), w in data.terms.items()]
        + [(-w, flat, c) for w, flat, c in terms],
    )
    residual = bounded(WindowOracle(error_data), k)
    if residual is None:
        return None, {}
    stats = {
        "hulls": hull_dims,
        "period_dimension": len(periods),
        "cosets": len(reps),
        "period_tests": tests,
        "period_mass_queries": diff_queries,
        "hull_mass_queries": original.queries,
    }
    return ("periodic", bg, residual), stats


def replay():
    # The carrier A excludes one physical axis. Four values on exactly two
    # quotient bits make the true period dimension d-3.
    d = 32
    top = 1 << (d - 1)
    a = ((1 << (d - 1)) - 1) // 3
    b = (a << 1) & (top - 1)
    bg_terms = [(2, [(top, 0)], 0), (1, [(top, 0), (a, 1)], 0), (-4, [(top, 0), (b, 1)], 0)]
    rng = Random(92)
    noise = {top | rng.getrandbits(d - 1): 7, rng.getrandbits(d - 1): 8}
    points = [(v, [(1 << i, (x >> i) & 1) for i in range(d)], 0) for x, v in noise.items()]
    data = Priced(d, bg_terms + points)
    answer, stats = solve(data, 2, 2)
    assert answer is not None and answer[0] == "periodic"
    _, bg, error = answer
    assert error == noise and stats["period_dimension"] == 29
    discrepancy = Priced(d, bg_terms + [(-v, eq, c) for (eq, c), v in bg.terms.items()])
    assert discrepancy.mass(()) == 0
    # One outside error also makes the uncorrected table aperiodic: a period
    # inside A must fix its unique nonzero site in the outside parallel coset.
    # A shift outside A would send the dense background into that singleton.
    assert all(z != 0 for z in noise.values()) and len([x for x in noise if x & top]) == 1
    too_narrow, _ = solve(data, 2, 1)
    assert too_narrow is None
    print("Robust boundary, recovered errors and priced queries", d, len(error), stats)
    # A tiny realized support takes the direct sparse exit.
    sparse, _ = solve(Priced(d, points), 2, 0)
    assert sparse == ("sparse", noise)


if __name__ == "__main__":
    replay()
