"""Acquire shared labels from simultaneous polynomial measurement identities."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import isqrt

from flint import nmod_mat, nmod_poly
from tower_divided_difference import independent_columns


def observation(key, values, degree, prime):
    powers = [1]
    for _ in range(degree):
        powers.append(powers[-1] * key % prime)
    return [a * b % prime for a in (1, *values) for b in powers]


def child_basis(weights, marks, budget, degree, prime, offset=0, pattern=None):
    width = len(marks[0])
    initial = (1,) if pattern is not None else (0,) * width
    records = {0: [(offset % prime, initial)]}
    extended = 0
    for i, (weight, updates) in enumerate(zip(weights, marks)):
        choices = defaultdict(list)
        for energy, values in records.items():
            for digit in range(-isqrt(budget - energy), isqrt(budget - energy) + 1):
                for key, features in values:
                    choices[energy + digit * digit].append(
                        (
                            (key + digit * weight) % prime,
                            (features[0] * int(pattern.get(i, digit) == digit),)
                            if pattern is not None
                            else tuple(
                                (v + digit * dv) % prime
                                for v, dv in zip(features, updates)
                            ),
                        )
                    )
                    extended += 1
        records = {}
        for energy, values in choices.items():
            rows = [observation(k, v, degree, prime) for k, v in values]
            chosen = independent_columns(nmod_mat(rows, prime).transpose())
            records[energy] = [values[j] for j in chosen]
    return [
        observation(k, v, degree, prime) for k, v in records.get(budget, [])
    ], extended


def determinant_labels(rows, dim, degree, prime):
    """One full-rank polynomial minor covers all informative constant pilots."""
    assert dim * degree < prime
    kernel, count = nmod_mat(rows, prime).nullspace()
    if not count:
        return [], 0
    coeffs = [
        [
            nmod_poly(
                [int(kernel[(1 + j) * (degree + 1) + a, b]) for a in range(degree + 1)],
                prime,
            )
            for j in range(dim)
        ]
        for b in range(count)
    ]

    def at(value):
        return nmod_mat([[int(f(value)) for f in row] for row in coeffs], prime)

    chosen, cols = [], []
    for value in range(dim * degree + 1):
        current = at(value)
        pivots = independent_columns(current.transpose())
        if len(pivots) > len(chosen):
            chosen = pivots
            cols = independent_columns(
                nmod_mat([[current[i, j] for j in range(dim)] for i in chosen], prime)
            )
        if len(chosen) == dim:
            break
    if not chosen:
        return [], 0
    # Interpolate this same minor at distinct nodes in the field.
    delta, basis = nmod_poly([], prime), nmod_poly([1], prime)
    for value in range(len(chosen) * degree + 1):
        mat = nmod_mat([[coeffs[i][j](value) for j in cols] for i in chosen], prime)
        discrepancy = (int(mat.det()) - int(delta(value))) % prime
        delta += basis * (discrepancy * pow(int(basis(value)), -1, prime) % prime)
        basis *= nmod_poly([-value, 1], prime)
    assert delta
    return sorted(int(x) for x, _ in delta.roots()), len(chosen)


def find_lift(weights, target, energy, prime):
    """Charged small leaf enumerator used only after a key is acquired."""
    nodes = 0

    def visit(i, remain, label, prefix):
        nonlocal nodes
        nodes += 1
        if i == len(weights):
            return prefix if remain == 0 and label == target else None
        for digit in range(-isqrt(remain), isqrt(remain) + 1):
            found = visit(
                i + 1,
                remain - digit * digit,
                (label + digit * weights[i]) % prime,
                prefix + (digit,),
            )
            if found is not None:
                return found
        return None

    return visit(0, energy, 0, ()), nodes


def native_run():
    n, prime, omega = 8, 337, 191
    half = n // 2
    left = [pow(omega, 2 * i, prime) for i in range(half)]
    right = [-omega * v % prime for v in left]
    probes = [[int(i == j) for j in range(half)] for i in range(half)]
    zero = [[0] * half for _ in range(half)]
    # Input-only degree menu. Early empty menus carry no assertion of emptiness.
    degree = 2
    stats = {"extensions": 0, "charts": 0, "labels": 0, "leaf_nodes": 0}
    for budget in range(1, 4 * n + 1):
        for el in range(budget + 1):
            er = budget - el
            for ml, mr in ((probes, zero), (zero, probes)):
                a, na = child_basis(left, ml, el, degree, prime)
                b, nb = child_basis(right, mr, er, degree, prime)
                stats["extensions"] += na + nb
                stats["charts"] += 1
                if not a or not b:
                    continue
                roots, _ = determinant_labels(a + b, half, degree, prime)
                stats["labels"] += len(roots)
                for root in roots:
                    u, nu = find_lift(left, root, el, prime)
                    v, nv = find_lift(right, root, er, prime)
                    stats["leaf_nodes"] += nu + nv
                    if u is not None and v is not None:
                        word = tuple(x for pair in zip(u, v) for x in pair)
                        assert sum(x * x for x in word) == budget
                        assert (
                            sum(x * pow(omega, i, prime) for i, x in enumerate(word))
                            % prime
                            == 0
                        )
                        assert budget == 6
                        print(
                            f"native n={n} p={prime} degree={degree} energy={budget} "
                            f"root={root} word={word} costs={stats}"
                        )
                        return
    raise AssertionError("no covered marked word")


def nested_run(n, prime, omega, cap, pair_marks=False):
    weights = tuple(pow(omega, i, prime) for i in range(n))
    degree = 2
    counts = Counter()

    @cache
    def solve(coeff, target, energy):
        counts[len(coeff)] += 1
        if energy == 0:
            return (0,) * len(coeff) if target == 0 else None
        if len(coeff) == 1:
            digit = isqrt(energy)
            if digit * digit == energy:
                for a in (-digit, digit):
                    if a * coeff[0] % prime == target:
                        return (a,)
            return None
        left, right = coeff[::2], coeff[1::2]
        half = len(left)
        active = [[int(i == j) for j in range(half)] for i in range(half)]
        zero = [[0] * half for _ in range(half)]
        for el in range(energy + 1):
            er = energy - el
            charts = [(active, zero, None, None), (zero, active, None, None)]
            # Pair marks cost a separate physical transfer. Each indicator
            # remains linear in its prefix flag when a digit is appended.
            if pair_marks and (el == 2 or er == 2):
                single = [(0,)] * half
                for j, k in combinations(range(half), 2):
                    for aj, ak in product((-1, 1), repeat=2):
                        pair = {j: aj, k: ak}
                        if el == 2:
                            charts.append((single, single, pair, None))
                        if er == 2:
                            charts.append((single, single, None, pair))
            for ml, mr, pl, pr in charts:
                la, nl = child_basis(left, ml, el, degree, prime, pattern=pl)
                rb, nr = child_basis(
                    tuple(-x for x in right), mr, er, degree, prime, target, pattern=pr
                )
                counts["extensions"] += nl + nr
                counts["charts"] += 1
                if not la or not rb:
                    continue
                roots, _ = determinant_labels(la + rb, len(ml[0]), degree, prime)
                counts["labels"] += len(roots)
                for key in roots:
                    u = solve(left, key, el)
                    if u is None:
                        continue
                    v = solve(right, (target - key) % prime, er)
                    if v is not None:
                        return tuple(x for pair in zip(u, v) for x in pair)
        return None

    for b in range(1, cap + 1):
        word = solve(weights, 0, b)
        if word is not None:
            assert sum(x * x for x in word) == b
            assert sum(c * x for c, x in zip(weights, word)) % prime == 0
            print(
                f"recursive n={n} p={prime} energy={b} word={word} costs={dict(counts)}"
            )
            return b
    print(f"recursive n={n} p={prime} empty menu through {cap} costs={dict(counts)}")
    return None


if __name__ == "__main__":
    native_run()
    assert nested_run(8, 337, 191, 32) == 6
    assert nested_run(16, 1153, 194, 4) is None
    assert nested_run(16, 1153, 194, 4, pair_marks=True) == 4
