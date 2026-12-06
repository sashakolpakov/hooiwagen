"""Select partial words in a prime-lattice basis by ordered polynomial evaluations."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement, product
from math import isqrt, prod
from random import Random

import numpy as np
from flint import fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from exact_svp import ldl

FIELD = 65537
CASES = {
    "small": (8, 3217, 279),
    "mixed": (16, 1153, 194),
    "large": (32, 79228162514264337593544297601, 10036722331269305444635444603),
    "norm8": (16, 99713, 43978),
    "norm14": (16, 4166689, 3129791),
}


def insert(pivots, row):
    for i, base in pivots:
        if row[i]:
            row = (row - row[i] * base) % FIELD
    support = np.flatnonzero(row)
    if not len(support):
        return False
    pivot = int(support[0])
    row = row * pow(int(row[pivot]), -1, FIELD) % FIELD
    pivots.append((pivot, row))
    pivots.sort(key=lambda pair: pair[0])
    return True


def retained(candidates, degree, stats, priority):
    size = len(candidates[0][0])
    terms = [term for j in range(degree + 1)
             for term in combinations_with_replacement(range(size), j)]
    records, pivots = [], []
    for coords, word in sorted(candidates, key=lambda entry: (priority(entry[1]), entry[0])):
        if not any(coords):
            records.append((coords, word))
        elif len(pivots) < len(terms):
            row = np.array([prod(coords[i] for i in term) % FIELD for term in terms],
                           dtype=np.int64)
            if insert(pivots, row):
                records.append((coords, word))
    stats["nonroot candidates"] += len(candidates)
    stats["nonroot kept"] += len(records)
    stats["max nonzero rank"] = max(stats["max nonzero rank"], len(pivots))
    return records


def run_case(n, p, root, degree, interleave=False, shuffle_seed=None, omit=None,
             audit=False):
    rows = reduce_rows(native_basis(n, p, root), .99)
    if interleave:
        order = sorted(range(n), key=lambda i: f"{i:0{(n-1).bit_length()}b}"[::-1])
        rows = [rows[i] for i in order]
    if shuffle_seed is not None:
        Random(shuffle_seed).shuffle(rows)
    assert abs(int(fmpz_mat(rows).det())) == p
    assert all(evaluate(row, root, p) == 0 for row in rows)
    stats = Counter()
    dropped = {}
    incumbent = min(map(energy, rows))
    axis = rows.pop(omit) if omit is not None else None
    axis_cost = energy(axis) if axis is not None else 0
    def dot_axis(word):
        return sum(a*b for a, b in zip(word, axis))
    def priority(word):
        return energy(word) if axis is None else axis_cost*energy(word) - dot_axis(word)**2

    def complete(candidates):
        best = None
        for coords, word in candidates:
            if axis is None:
                settings = [0] if any(coords) else []
            elif any(coords):
                k = -dot_axis(word)//axis_cost
                settings = [k, k+1]
            else:
                settings = [-1, 1]
            for k in settings:
                out = tuple(x+k*a for x, a in zip(word, axis)) if k else word
                key = (energy(out), coords+(k,))
                if best is None or key < best[0]:
                    best = (key, out)
        return best[0][1], best[1]

    def visit(first, last):
        if last == first + 1:
            digits = sorted((i for i in range(-degree-1, degree+2) if i),
                            key=lambda i: (i*i, i))[:degree+1]
            if audit:
                dropped[first, last] = (min(digits+[0]), max(digits+[0]))
            return [((i,), tuple(i * x for x in rows[first])) for i in [0, *digits]]
        middle = (first + last) // 2
        left, right = visit(first, middle), visit(middle, last)
        candidates = ((u+v, tuple(i+j for i, j in zip(a, b)))
                      for (u, a), (v, b) in product(left, right))
        if first == 0 and last == len(rows):
            stats["root checks"] = len(left)*len(right)
            return complete(candidates)
        candidates = list(candidates)
        kept = retained(candidates, degree, stats, priority)
        if audit:
            known = {coord for coord, _ in kept}
            dropped[first, last] = [coord for coord, _ in candidates if coord not in known]
        return kept

    coords, word = visit(0, len(rows))
    assert any(coords) and evaluate(word, root, p) == 0
    if audit:
        if axis is not None:
            raise ValueError("The finite audit uses an unprojected basis.")
        audit_stats, repair = audit_omissions(rows, dropped, energy(word)-1)
        stats.update(audit_stats)
        if repair is not None:
            word = repair
            assert any(word) and evaluate(word, root, p) == 0
    return incumbent, energy(word), word, stats


def audit_omissions(rows, dropped, cap):
    """Exact finite control using real projection followed by integral suffix slices."""
    stats = Counter()
    best = None
    n = len(rows)
    for (first, last), omitted in dropped.items():
        block = list(range(first, last))
        order = [j for j in range(n) if j not in block] + block
        basis = [rows[j] for j in order]
        gram = [[sum(a*b for a, b in zip(x, y)) for y in basis] for x in basis]
        lower, diag = ldl(gram)
        m = n-len(block)
        if len(block) == 1:
            radius = isqrt(cap*diag[-1].denominator//diag[-1].numerator)
            lo, hi = omitted
            omitted = [(j,) for j in range(-radius, radius+1) if not lo <= j <= hi]
        for fixed in omitted:
            z = [0]*m + list(fixed)
            def center(i):
                return -sum(lower[j][i]*z[j] for j in range(i+1, n))
            used = sum(diag[i]*(z[i]-center(i))**2 for i in range(m, n))
            stats["omission fibers"] += 1
            if used > cap:
                stats["excluded by real projection"] += 1
                continue

            def visit(i, used):
                nonlocal best
                stats["integer search nodes"] += 1
                if i < 0:
                    word = tuple(sum(a*b for a, b in zip(z, col)) for col in zip(*basis))
                    assert any(word) and energy(word) == used <= cap
                    if best is None or energy(word) < energy(best):
                        best = word
                    return
                c = center(i)
                numer, denom = c.numerator, c.denominator
                rad2 = (cap-used)*denom**2/diag[i]
                radius = isqrt(rad2.numerator//rad2.denominator)
                low = -((radius-numer)//denom)
                high = (numer+radius)//denom
                for value in range(low, high+1):
                    z[i] = value
                    visit(i-1, used+diag[i]*(value-c)**2)

            visit(m-1, used)
    return stats, best


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES, default="mixed", nargs="?")
    parser.add_argument("--degree", type=int, default=2)
    parser.add_argument("--interleave", action="store_true")
    parser.add_argument("--shuffle-seed", type=int)
    parser.add_argument("--omit", type=int)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    assert 0 <= args.degree < FIELD//2
    print(run_case(*CASES[args.case], args.degree, args.interleave, args.shuffle_seed,
                   args.omit, args.audit))
