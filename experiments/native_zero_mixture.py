"""Native prefix cuts from exact positive combinations of affine comparisons.

The priced scan uses a native LLL incumbent, a real Schur projection and a
fixed menu of signed rotations of LLL rows and their pair edits. An exact
whole-lattice enumeration runs afterwards and identifies the occupied cuts.
"""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import lcm

import numpy as np
from flint import fmpq_mat, fmpz_mat
from scipy.optimize import linprog

from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball, matrix
from native_full_lane_join import lll_basis, matmul, transpose


def rotation_division(raw, n, p, omega, cap):
    """Independent control when two tied words belong to a common rotation orbit."""
    identity = fmpq_mat([[int(i == j) for j in range(n)] for i in range(n)])
    rotation = fmpq_mat([[-r[-1], *r[:-1]] for r in identity.tolist()])
    powers = identity
    shifts = fmpq_mat(raw)
    hits = set()
    for _ in range(1, 2*n):
        powers = powers*rotation
        trial = shifts*(powers-identity).inv()
        for row in trial.tolist():
            if all(x.denominator == 1 for x in row):
                word = tuple(map(int, row))
                if any(word) and energy(word) <= cap and evaluate(word, omega, p) == 0:
                    hits.add(word)
    return dict(divisions=(2*n-1)*len(raw), through_incumbent=dict(Counter(map(energy,hits))))


def integer_rows(rows):
    return [tuple(map(int, row)) for row in rows.tolist()]


def moves_from_rows(rows, use_pairs, cap, expensive, relative_rotations):
    sources = list(rows)
    if use_pairs:
        pairs = list(combinations(rows, 2))
        if relative_rotations:
            pairs.extend((u,u) for u in rows)
        for left, right in pairs:
            for _ in range(len(left) if relative_rotations else 1):
                for sign in (-1, 1):
                    sources.append(tuple(x + sign*y for x, y in zip(left, right)))
                right = (-right[-1],)+right[:-1]
    moves = set()
    for source in sources:
        # Equal-energy words through cap differ by squared norm at most 4 cap.
        if (cap if expensive else 1) <= energy(source) <= 4*cap:
            v = tuple(source)
            for _ in range(2*len(v)):
                moves.add(v)
                v = (-v[-1],) + v[:-1]
    return sorted(moves)


def certificate(equations, active, target):
    # HiGHS proposes independent basic columns. Check the proposed face and
    # solve its original integer equations; do not accept approximate signs.
    cols = fmpq_mat(equations[:, active].astype(int).tolist())
    rhs = fmpq_mat([[s] for s in target])
    if cols.rank() != len(active):
        return None
    weights = (cols.transpose()*cols).inv()*cols.transpose()*rhs
    coeffs = [Fraction(str(z[0])) for z in weights.tolist()]
    if cols*weights != rhs or min(coeffs) <= 0:
        return None
    den = lcm(*(s.denominator for s in coeffs))
    return [int(s*den) for s in coeffs]


def run(n, p, omega, cut, use_pairs, expensive, relative_rotations, offset=0):
    seed = native_basis(n, p, omega)
    rows = [tuple(row) for row in matmul(transpose(lll_basis(matmul(seed, transpose(seed)))), seed)]
    rows = rows[offset:]+rows[:offset]
    basis = fmpz_mat(rows)
    gram = fmpq_mat(basis*basis.transpose())
    cap = min(map(energy, rows))
    raw = moves_from_rows(rows, use_pairs, cap, expensive, relative_rotations)
    change = fmpq_mat(raw)*fmpq_mat(basis).inv()
    assert all(z.denominator == 1 for row in change.tolist() for z in row)
    shifts = np.array(integer_rows(change), dtype=np.int64)
    normals = 2*np.array(integer_rows(fmpz_mat(raw)*basis.transpose()), dtype=np.int64)
    lengths = np.array([energy(u) for u in raw], dtype=np.int64)
    g = gram.tolist()
    front = fmpq_mat([r[:cut] for r in g[:cut]])
    cross = fmpq_mat([r[cut:] for r in g[:cut]])
    back = fmpq_mat([r[cut:] for r in g[cut:]])
    schur = front-cross*back.inv()*cross.transpose()
    prefixes, prefix_nodes = ball(matrix(schur), (0,)*cut, Fraction(cap))
    work = Counter()
    results = {}
    for x in prefixes:
        # Rival x+shift_front nonzero keeps the origin excluded for every y.
        eligible = np.any(shifts[:, :cut]+x, axis=1) & np.any(normals[:, cut:], axis=1)
        ids = np.flatnonzero(eligible)
        b = normals[ids, cut:]
        a = lengths[ids]+normals[ids, :cut]@np.array(x)
        eq = np.vstack([np.ones(len(ids), dtype=np.int64), b.T])
        rhs = [1] + [0]*(n-cut)
        work['eligible comparisons'] += len(ids)
        work['LPs'] += 1
        opt = linprog(a, A_eq=eq, b_eq=rhs, bounds=(0, None), method='highs')
        if not opt.success or opt.fun > 1e-7:
            results[x] = ('open', [], [])
            continue
        active = np.flatnonzero(opt.x > 1e-8)
        nums = certificate(eq, active, rhs)
        if nums is None:
            results[x] = ('open', [], [])
            continue
        mean = sum(int(a[i])*num for i, num in zip(active, nums))
        if mean > 0:
            results[x] = ('open', [], [])
            continue
        cuts = [(int(a[i]), tuple(map(int, b[i]))) for i in active]
        results[x] = ('exclude' if mean < 0 else 'equal', cuts, nums)
        work['exact certificates'] += 1
    # Read full-rank equalities immediately, including all failures. This
    # produces and verifies physical words before computing any shell.
    decoded = {}
    for x, (kind, cuts, _) in results.items():
        if kind != 'equal':
            continue
        B = fmpq_mat([list(b) for _, b in cuts])
        if B.rank() < n-cut:
            continue
        q = fmpq_mat([[-a] for a, _ in cuts])
        y = (B.transpose()*B).inv()*B.transpose()*q
        work['full rank reads'] += 1
        if B*y != q or any(c[0].denominator != 1 for c in y.tolist()):
            continue
        exterior = tuple(int(c[0]) for c in y.tolist())
        word = tuple(sum(v*r[i] for v,r in zip(x+exterior, rows)) for i in range(n))
        assert evaluate(word, omega, p) == 0
        if any(word) and energy(word) <= cap:
            decoded[x] = word
    baseline = rotation_division(raw, n, p, omega, cap)
    # Independent audit. No shell word or true minimum is read by the LPs.
    points, audit_nodes = ball(matrix(gram), (0,)*n, Fraction(cap))
    levels = {}
    for z in points:
        if any(z):
            word = tuple(sum(c*r[i] for c,r in zip(z,rows)) for i in range(n))
            assert evaluate(word, omega, p) == 0
            levels[z] = energy(word)
    mu = min(levels.values())
    minima = [z for z in levels if levels[z] == mu]
    outcome = Counter()
    occupied = Counter()
    example = None
    for x, (kind, cuts, nums) in results.items():
        rank = fmpz_mat([list(b) for _, b in cuts]).rank() if kind == 'equal' else 0
        outcome[kind, rank] += 1
        winners = [z for z in minima if z[:cut] == x]
        if winners:
            occupied[kind, rank] += 1
            assert kind != 'exclude'
            for z in winners:
                assert all(a+sum(a1*b1 for a1, b1 in zip(b, z[cut:])) == 0 for a, b in cuts)
            if kind == 'equal' and (example is None or rank > example['rank']):
                example = dict(prefix=x, rank=rank, cuts=cuts, weights=nums,
                               shell_completions=[z[cut:] for z in winners])
    return dict(input=(n,p,omega), cut=cut, offset=offset, incumbent=cap, minimum=mu, minimum_words=len(minima),
                moves=len(raw), least_move_energy=min(map(energy, raw)),
                prefix_nodes=prefix_nodes, prefixes=len(results),
                costs=dict(work), all_outcomes=dict(outcome), occupied_outcomes=dict(occupied),
                decoded=decoded, example=example, orbit_division_control=baseline,
                audit_nodes=audit_nodes, audited_words=len(levels))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=8)
    parser.add_argument('--p', type=int, default=3217)
    parser.add_argument('--omega', type=int, default=279)
    parser.add_argument('--cut', type=int, default=5)
    parser.add_argument('--offset', type=int, default=0, help='cyclic offset of the native LLL basis ordering')
    parser.add_argument('--single', action='store_true', help='use only rotations of individual LLL rows')
    parser.add_argument('--include-cheap', action='store_true', help='include shifts that improve the original incumbent')
    parser.add_argument('--relative-rotations', action='store_true', help='try independently rotated row pairs')
    args = parser.parse_args()
    print(run(args.n, args.p, args.omega, args.cut, not args.single, not args.include_cheap,
              args.relative_rotations, args.offset))
