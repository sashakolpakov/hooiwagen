"""Recover hidden ordinary summands from the public Gram and scalar.

Run python3 experiments/hidden_even_graph_acquisition.py. Add --witness to print
the complete shortest vectors in the public bases. Requires python-flint.
LLL supplies trial vectors. An exact integral basis verifies the splitting, and
rational ellipsoid enumeration excludes roots in the recovered components.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import isqrt
from random import Random
from time import perf_counter

from flint import fmpq_mat, fmpz_mat as Matrix

from even_rank_two_graph import SLOPE, rotate


def table(m):
    return [[int(a) for a in row] for row in m.tolist()]


def integer_matrix(m):
    values = table(m)
    assert fmpq_mat(values) == m
    return Matrix(values)


def public_fixture(t):
    n, d = 16 * t, 32 * t
    v = tuple(SLOPE[i // t] if i % t == 0 else 0 for i in range(n))
    basis, action = Matrix(d, d), Matrix(d, d)
    for j in range(n):
        basis[j, j], basis[n + j, n + j] = 1, 4
        for i, z in enumerate(v):
            basis[n + i, j] = z
        for track in (0, n):
            action[track + (j + 1) % n, track + j] = 1 if j + 1 < n else -1
        v = rotate(v)
    gram = integer_matrix((basis.transpose() * basis) / 4)
    rng = Random(80 + t)
    rows = [[int(i == j) for j in range(d)] for i in range(d)]
    for _ in range(3):
        order = list(range(d))
        rng.shuffle(order)
        for i, a in enumerate(order):
            b = order[(i + 1) % d]
            sign = rng.choice((-1, 1))
            rows[a] = [x + sign * y for x, y in zip(rows[a], rows[b])]
    rng.shuffle(rows)
    change = Matrix(rows)
    public_gram = change * gram * change.transpose()
    public_action = change.inv(integer=True).transpose() * action * change.transpose()
    return public_gram, public_action


def trial_rows(g):
    d = g.nrows()
    trials = []
    for i in range(d):
        q = int(g[i, i])
        if q <= 6:
            trials.append((q, {i: 1}))
    for i, j in combinations(range(d), 2):
        for sign in (-1, 1):
            q = int(g[i, i] + g[j, j] + 2 * sign * g[i, j])
            if q <= 6:
                trials.append((q, {i: 1, j: sign}))
    for q, entries in sorted(trials, key=lambda trial: trial[0]):
        yield q, Matrix([[entries.get(i, 0) for i in range(d)]])


def independent_orbits(g, action):
    d = g.nrows()
    accepted = []
    for cost, vector in trial_rows(g):
        w = vector
        orbit = []
        for _ in range(d // 2):
            orbit.append(w.tolist()[0])
            w = w * action.transpose()
        assert w == -vector
        if not accepted:
            accepted = orbit
            witness = (cost, vector)
            continue
        full = Matrix(accepted + orbit)
        if full.det():
            return full, witness
    return None


def components(g):
    unseen = set(range(g.nrows()))
    parts = []
    while unseen:
        root = min(unseen)
        todo, part = [root], []
        unseen.remove(root)
        while todo:
            row = todo.pop()
            part.append(row)
            adjacent = [j for j in unseen if g[row, j]]
            unseen.difference_update(adjacent)
            todo.extend(adjacent)
        parts.append(sorted(part))
    return parts


def acquire_blocks(g, action):
    result = independent_orbits(g, action)
    if result is None:
        return None
    probes, witness = result
    parts = components(probes * g * probes.transpose())
    if max(map(len, parts)) > 32:
        raise ValueError("The probe components exceed the exact-search budget.")
    plane_basis = probes.transpose()
    inverse = plane_basis.inv()
    d = g.nrows()
    bases = []
    for part in parts:
        inclusion = Matrix([[plane_basis[i, j] for j in part] for i in range(d)])
        readings = fmpq_mat([[inverse[j, k] for k in range(d)] for j in part])
        projection = integer_matrix(inclusion * readings)
        hnf = table(projection.transpose().hnf())
        bases.append(Matrix([row for row in hnf if any(row)]))
    assert abs(Matrix([row for h in bases for row in h.tolist()]).det()) == 1
    assert all((a * g * b.transpose()).is_zero() for a, b in combinations(bases, 2))
    return bases, witness


def count_through_two(g):
    # Exact LDL and rational interval bounds on every ellipsoid node.
    d = g.nrows()
    u = [[Fraction(0) for _ in range(d)] for _ in range(d)]
    diagonal = []
    for i in range(d):
        diagonal.append(int(g[i, i]) - sum(diagonal[k] * u[k][i] ** 2 for k in range(i)))
        assert diagonal[i] > 0
        u[i][i] = Fraction(1)
        for j in range(i + 1, d):
            residual = int(g[i, j]) - sum(diagonal[k] * u[k][i] * u[k][j] for k in range(i))
            u[i][j] = Fraction(residual) / diagonal[i]
    word = [0] * d
    count = nodes = 0

    def visit(i, remaining):
        nonlocal count, nodes
        nodes += 1
        if i < 0:
            count += any(word)
            return
        center = -sum((u[i][j] * word[j] for j in range(i + 1, d)), Fraction(0))
        c, den = center.as_integer_ratio()
        radius2 = remaining / diagonal[i]
        h = isqrt(radius2.numerator * den ** 2 // radius2.denominator)
        for v in range(-((h - c) // den), (c + h) // den + 1):
            word[i] = v
            visit(i - 1, remaining - diagonal[i] * (v - center) ** 2)
        word[i] = 0

    visit(d - 1, Fraction(2))
    return count, nodes


def recover(public_gram, public_action):
    d = public_gram.nrows()
    assert public_action.transpose() * public_gram * public_action == public_gram
    for attempt in range(4):
        order = list(range(d))
        if attempt:
            Random(attempt).shuffle(order)
        perm = Matrix([[int(i == j) for i in order] for j in range(d)])
        initial = perm * public_gram * perm.transpose()
        g, reduction = initial.lll(transform=True, rep="gram", gram="exact")
        change = reduction * perm
        assert change * public_gram * change.transpose() == g
        action = change.inv(integer=True).transpose() * public_action * change.transpose()
        result = acquire_blocks(g, action)
        if result is not None:
            break
    else:
        raise ValueError("The four LLL trials did not produce a full certified splitting.")
    bases, (cost, witness) = result
    witness = witness * change
    assert (witness * public_gram * witness.transpose())[0, 0] == cost == 4
    assert all(public_gram[i, i] % 2 == 0 for i in range(public_gram.nrows()))
    successors = []
    for a in bases:
        moved = a * action.transpose() * g
        hits = [j for j, b in enumerate(bases) if not (moved * b.transpose()).is_zero()]
        assert len(hits) == 1 and a.nrows() == bases[hits[0]].nrows()
        successors.append(hits[0])
    visited, i = set(), 0
    while i not in visited:
        visited.add(i)
        i = successors[i]
    assert i == 0 and len(visited) == len(bases)
    first = bases[0]
    local = (first * g * first.transpose()).lll(rep="gram", gram="exact")
    roots, nodes = count_through_two(local)
    assert roots == 0
    return cost, table(witness)[0], [a.nrows() for a in bases], nodes, attempt + 1


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--witness", action="store_true", help="print each shortest vector in the input basis")
    options = parser.parse_args()
    for t in (1, 2, 4):
        start = perf_counter()
        g, action = public_fixture(t)
        cost, witness, dims, nodes, attempts = recover(g, action)
        print(f"Degree {16*t}, smallest input diagonal {min(g[i,i] for i in range(g.nrows()))}, "
              f"LLL trials {attempts}, block dimensions {dims}, root-search nodes {nodes}, "
              f"certified squared minimum {cost}, elapsed {perf_counter()-start:.2f} s.", flush=True)
        if options.witness:
            print("Witness in the public basis", witness, flush=True)


if __name__ == "__main__":
    main()
