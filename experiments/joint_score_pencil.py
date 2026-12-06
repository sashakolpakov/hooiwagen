"""Exact integer target selection using row identities of two score sets.

Run with python-flint. A None result means that a declared cap was exceeded.
"""

from dataclasses import dataclass
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random

from flint import fmpq_poly, fmpz_mat, fmpz_poly


def pivot_columns(matrix):
    reduced, _, rank = matrix.rref()
    pivots = []
    start = 0
    for row in range(rank):
        while not reduced[row, start]:
            start += 1
        pivots.append(start)
        start += 1
    return pivots


def basis_rows(matrix):
    return pivot_columns(matrix.transpose())


def alphabet(scores, moduli):
    return [sorted({v % m for v in scores}) for m in moduli]


def columns(moduli, classes, baseline):
    return [(m, a) for m, residues, base in zip(moduli, classes, baseline)
            for a in residues if a != base]


def evaluation(scores, sensors, degree):
    rows = []
    for y in scores:
        powers = [y**j for j in range(degree + 1)]
        row = powers.copy()
        for m, residue in sensors:
            row.extend(powers if y % m == residue else [0] * len(powers))
        rows.extend(row)
    return fmpz_mat(len(scores), (degree + 1) * (1 + len(sensors)), rows)


@dataclass(frozen=True)
class Summary:
    points: tuple
    low: int
    high: int


def summarize(values, moduli, degree):
    points = sorted(set(values))
    residues = alphabet(points, moduli)
    sensors = columns(moduli, residues, [items[0] for items in residues])
    pivots = basis_rows(evaluation(points, sensors, degree))
    return Summary(tuple(points[i] for i in pivots), points[0], points[-1])


def plus(left, right, moduli, degree):
    pivots = summarize((x + y for x in left.points for y in right.points),
                       moduli, degree)
    return Summary(pivots.points, left.low + right.low, left.high + right.high)


def balanced(leaves, moduli, degree):
    level = [summarize(leaf, moduli, degree) for leaf in leaves]
    while len(level) > 1:
        next_level = [plus(level[i], level[i + 1], moduli, degree)
                      for i in range(0, len(level) - 1, 2)]
        if len(level) % 2:
            next_level.append(level[-1])
        level = next_level
    return level[0]


def identities(keys, sensors, active, degree):
    matrix = evaluation(keys, sensors, degree)
    null, dim = matrix.nullspace()
    width = degree + 1
    groups = [0] + [i + 1 for i, sensor in enumerate(sensors) if sensor in active]
    return [[fmpz_poly([null[g * width + j, col] for j in range(width)])
             for g in groups] for col in range(dim)]


def numeric(pencil, y, cols):
    return fmpz_mat(len(pencil), len(cols), [row[c](y) for row in pencil for c in cols])


def generic_pivots(pencil, cols, degree):
    limit = min(len(pencil), len(cols))
    best = ([], [])
    for y in range(degree * limit + 1):
        matrix = numeric(pencil, y, cols)
        pivots = pivot_columns(matrix)
        if len(pivots) > len(best[1]):
            actual = [cols[i] for i in pivots]
            best = (basis_rows(numeric(pencil, y, actual)), actual)
        if len(best[1]) == limit:
            break
    return best


def polynomial_det(square, degree):
    size = len(square)
    if size == 0:
        return fmpz_poly([1])
    values = [numeric(square, i, range(size)).det()
              for i in range(degree * size + 1)]
    result = fmpq_poly([])
    binomial = fmpq_poly([1])
    order = 0
    while values:
        result += binomial * values[0]
        values = [b - a for a, b in zip(values, values[1:])]
        order += 1
        binomial = binomial * fmpq_poly([1 - order, 1]) / order
    assert result.denom() == 1
    return result.numer()


def crt(residues, moduli):
    y, period = 0, 1
    for a, m in zip(residues, moduli):
        step = ((a - y) * pow(period, -1, m)) % m
        y += period * step
        period *= m
    return y, period


def integer_roots(poly, lo, hi):
    assert poly != 0
    return {int(v) for v, _ in poly.roots() if lo <= v <= hi}


def discover_read_set(pencil, active, moduli, width, degree, cap, lift_cap):
    """Find enough read moduli of joint projected nullity at most cap."""
    all_cols = tuple(range(1, len(active) + 1))

    @cache
    def rank(cols):
        return len(generic_pivots(pencil, cols, degree)[1])

    for cost in range(min(cap, len(active)) + 1):
        for seed in combinations(all_cols, cost):
            remaining = tuple(i for i in all_cols if i not in seed)
            r = rank(remaining)
            fixed = set(seed)
            if r:
                for i in remaining:
                    if rank(tuple(j for j in remaining if i != j)) < r:
                        fixed.add(i)
            read = {m for m in moduli if all(i in fixed for i, (q, _) in
                                              enumerate(active, 1) if q == m)}
            if width <= prod(read) * lift_cap:
                return read
    return None


def select(left, right, target, moduli, degree=1, free_cap=4, lift_cap=100,
           read_moduli=None):
    """Return (exhaustive candidate set or None, diagnostics) for left + right.

    read_moduli selects sensors used for decoding. Other sensors aid elimination.
    """
    if degree < 0 or min(free_cap, lift_cap) < 0:
        raise ValueError("degree and caps must be nonnegative")
    if any(m < 2 or gcd(m, prod(moduli[:j])) != 1 for j, m in enumerate(moduli)):
        raise ValueError("pairwise coprime positive moduli are required")
    chosen = set(moduli if read_moduli is None else read_moduli)
    if not chosen.issubset(moduli):
        raise ValueError("a read modulus must be in the sensor dictionary")
    lo, hi = max(left.low, target - right.high), min(left.high, target - right.low)
    if lo > hi:
        return set(), {"branch": "range"}
    reflected = [target - y for y in right.points]
    lc, rc = alphabet(left.points, moduli), alphabet(reflected, moduli)
    shared = [sorted(set(a) & set(b)) for a, b in zip(lc, rc)]
    if any(not s for s in shared):
        return set(), {"branch": "residue"}
    bases = [s[0] for s in shared]
    union = [sorted(set(a) | set(b)) for a, b in zip(lc, rc)]
    sensors = columns(moduli, union, bases)
    active = columns(moduli, shared, bases)
    pencil = identities(left.points, sensors, active, degree)
    pencil += identities(reflected, sensors, active, degree)
    pencil = [row for row in pencil if any(row)]
    nuisance = [i for i, (m, _) in enumerate(active, 1) if m not in chosen]
    read = [i for i, (m, _) in enumerate(active, 1) if m in chosen]
    order = nuisance + read
    # Choose a generic pivot basis maximizing the number of nuisance pivots.
    _, nuisance_pivots = generic_pivots(pencil, nuisance, degree)
    rows, pivots = generic_pivots(pencil, nuisance_pivots + read, degree)
    # Some specialization can lose nuisance rank while retaining full rank.
    # Reorder by testing the independence of that fixed nuisance basis first.
    if not set(nuisance_pivots).issubset(pivots):
        rank = len(pivots)
        for y in range(degree * (rank + len(nuisance_pivots)) + 1):
            if numeric(pencil, y, nuisance_pivots).rank() != len(nuisance_pivots):
                continue
            matrix = numeric(pencil, y, nuisance_pivots + read)
            indices = pivot_columns(matrix)
            if len(indices) == rank:
                pivots = [(nuisance_pivots + read)[i] for i in indices]
                rows = basis_rows(numeric(pencil, y, pivots))
                break
        assert set(nuisance_pivots).issubset(pivots)
    aug_rows, aug_cols = generic_pivots(pencil, order + [0], degree)
    rank = len(pivots)
    free = [i for i in read if i not in pivots]
    info = {"rank": rank, "free_read": len(free), "full_nullity": len(active) - rank}

    def checked(candidates):
        return {v for v in candidates if all(v % m in rs for m, rs in zip(moduli, shared))
                and all(row[0](v) + sum(row[i](v) for i, (m, a) in enumerate(active, 1)
                                        if v % m == a) == 0 for row in pencil)}

    if len(aug_cols) > rank:
        determinant = polynomial_det([[pencil[i][j] for j in aug_cols] for i in aug_rows],
                                     degree)
        info["branch"] = "inconsistent"
        return checked(integer_roots(determinant, lo, hi)), info
    info["branch"] = "rational"
    if len(free) > free_cap:
        if read_moduli is None:
            found = discover_read_set(pencil, active, moduli, hi - lo + 1,
                                      degree, free_cap, lift_cap)
            if found is not None and found != chosen:
                keys, found_info = select(left, right, target, moduli, degree, free_cap,
                                          lift_cap, read_moduli=found)
                found_info["acquired_read_moduli"] = tuple(sorted(found))
                return keys, found_info
        return None, info
    square = [[pencil[i][j] for j in pivots] for i in rows]
    delta = polynomial_det(square, degree)
    candidates = integer_roots(delta, lo, hi)
    for bits in product((0, 1), repeat=len(free)):
        known = dict(zip(free, bits))
        rhs = [-pencil[i][0] - sum((pencil[i][j] for j in free if known[j]),
                                   fmpz_poly([])) for i in rows]
        for position, column in enumerate(pivots):
            if column not in read:
                continue
            replaced = [row[:position] + [rhs[i]] + row[position + 1:]
                        for i, row in enumerate(square)]
            numerator = polynomial_det(replaced, degree)
            if numerator == 0 or numerator == delta:
                known[column] = int(numerator == delta)
                continue
            candidates.update(integer_roots(numerator, lo, hi))
            candidates.update(integer_roots(numerator - delta, lo, hi))
            break
        else:
            fixed, read_order = [], []
            for m, baseline in zip(moduli, bases):
                if m in chosen:
                    hits = [a for i, (mod, a) in enumerate(active, 1)
                            if mod == m and known[i]]
                    if len(hits) > 1:
                        break
                    fixed.append(hits[0] if hits else baseline)
                    read_order.append(m)
            else:
                residue, period = crt(fixed, read_order)
                first = lo + (residue - lo) % period
                count = max(0, (hi - first) // period + 1)
                if count > lift_cap:
                    info["branch"] = "lift cap"
                    return None, info
                candidates.update(first + k * period for k in range(count))
    return checked(candidates), info


def primes_after(start, count):
    items = []
    v = start
    while len(items) < count:
        v += 1
        if all(v % j for j in range(2, isqrt(v) + 1)):
            items.append(v)
    return items


def matching_example(k=8):
    """Independent binary choices on each edge of two alternating matchings."""
    moduli = primes_after(4 * k, 2 * k)
    weights = [prod(moduli) // m for m in moduli]
    total = sum(weights)
    # Each edge knows just one relative bit. Neither global reading is a
    # marginal endpoint. No global pattern enters the join or its readout.
    pattern = [(i // 2) % 2 for i in range(2 * k)]
    def edge(i, flip=False):
        j = (i + 1) % (2 * k)
        same = (pattern[i] == pattern[j]) != flip
        return (0, weights[i] + weights[j]) if same else (weights[i], weights[j])

    left_menu = [edge(i) for i in range(0, 2 * k, 2)]
    right_menu = [tuple(-w for w in edge(i)) for i in range(1, 2 * k, 2)]
    left = balanced(left_menu, moduli, 1)
    right = balanced(right_menu, moduli, 1)
    hits, info = select(left, right, 0, moduli, free_cap=0)
    planted = sum(w * b for w, b in zip(weights, pattern))
    assert hits == {planted, total - planted} and info["free_read"] == 0
    for y in hits:
        bits = [((y % m) * pow(w, -1, m)) % m for m, w in zip(moduli, weights)]
        assert set(bits) <= {0, 1}
        pairs = [weights[i] * bits[i] + weights[(i + 1) % (2 * k)] * bits[(i + 1) % (2 * k)]
                 for i in range(2 * k)]
        assert all(v in leaf for v, leaf in zip(pairs[::2], left_menu))
        assert all(-v in leaf for v, leaf in zip(pairs[1::2], right_menu))
        assert sum(pairs[::2]) == y == sum(pairs[1::2])

    flipped = right_menu.copy()
    flipped[0] = tuple(-w for w in edge(1, flip=True))
    misses, miss_info = select(left, balanced(flipped, moduli, 1), 0, moduli, free_cap=0)
    assert misses == set()
    return {"keys_per_side": 2**k, "basis": (len(left.points), len(right.points)),
            "shared": len(hits), "winning_branch": info, "flipped_shared": len(misses),
            "flipped_branch": miss_info}


def regression_checks():
    rng = Random(451)
    unknowns = projected = verified = 0
    moduli = [3, 5, 7]
    for _ in range(125):
        d = rng.randrange(3)
        leaves = [sorted({rng.randrange(-13, 14) for _ in range(4)}) for _ in range(4)]
        left = balanced(leaves[:2], moduli, d)
        right = balanced(leaves[2:], moduli, d)
        scores = [{a + b for a in leaves[i] for b in leaves[i + 1]} for i in (0, 2)]
        target = rng.randrange(-18, 19)
        truth = scores[0] & {target - y for y in scores[1]}
        keys, info = select(left, right, target, moduli, d, free_cap=5,
                            lift_cap=64, read_moduli=moduli[2:])
        if keys is None:
            unknowns += 1
            continue
        assert truth <= keys
        assert (keys & scores[0] & {target - y for y in scores[1]}) == truth
        projected += info.get("full_nullity", 0) > info.get("free_read", 0)
        verified += 1
    assert projected and verified
    a = summarize(range(20), [2, 3], 0)
    assert select(a, a, 19, [2, 3], 0, free_cap=0, read_moduli=[2, 3])[0] is None
    assert select(a, a, 19, [2, 3], 0, free_cap=3, lift_cap=0)[0] is None
    mods = [2, 3, 5, 7]
    l = summarize(range(30), mods, 0)
    r = summarize(range(-54, -24), mods, 0)
    candidates, info = select(l, r, 0, mods, 0, free_cap=1, lift_cap=3)
    assert candidates == set(range(25, 30)) and info["acquired_read_moduli"] == (2,)
    return {"completed": verified, "projected_nullity_smaller": projected,
            "reported_unknown": unknowns}


def native_example():
    from joint_raw_target import Features, TargetSolver

    p, omega = 113, 35
    weights = tuple((pow(omega, i, p) + p // 2) % p - p // 2 for i in range(8))
    moduli = [3, 7, 11]
    dictionary = Features(1, tuple(moduli))
    source = TargetSolver(weights, 5, dictionary)
    total = -p

    def grade_summary(node, e):
        return Summary(node.reps[e], -node.maximum[e], node.maximum[e])

    left = grade_summary(source.root.left, 2)
    right = grade_summary(source.root.right, 3)
    reflected = tuple(total - x for x in right.points)
    assert dictionary.projected_gcd(left.points, reflected) is None
    candidates, info = select(left, right, total, moduli, 1, free_cap=2, lift_cap=0)
    assert candidates == {17} and info["free_read"] == 2 and info["branch"] == "rational"
    verifier = TargetSolver(weights, 5, Features(6, (13, 17)))
    y, = candidates
    first = verifier.target(verifier.root.left, 2, y)
    second = verifier.target(verifier.root.right, 3, total - y)
    assert first.complete and second.complete and first.count * second.count > 0
    word = tuple(v for pair in zip(first.witness, second.witness) for v in pair)
    assert sum(v*v for v in word) == 5 and sum(v*w for v, w in zip(word, weights)) == total
    return {"target": total, "left_key": y, "free_read": info["free_read"], "word": word}


if __name__ == "__main__":
    print("Native rational join", native_example())
    print("Exact planted joins", matching_example())
    print("Random exhaustive containment checks", regression_checks())
