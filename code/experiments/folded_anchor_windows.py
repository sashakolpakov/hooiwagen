"""Price Gaussian spans of input-derived native LLL anchors and check folded windows.

Requires python-flint. The default split prime was the 38th prime tried in
the interval starting at 2^16. Its winning vector is a signed sum of two
anchors, and direct .99 LLL also attains its energy. No candidate word enters the search. The
optional lower-shell check is independent and runs after witness discovery.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import isqrt, prod

from flint import fmpz, fmpz_mat


def energy(word):
    return sum(x * x for x in word)


def evaluate(word, root, modulus):
    value = 0
    for coefficient in reversed(word):
        value = (value * root + coefficient) % modulus
    return value


def native_basis(n, p, omega):
    inverse = pow(pow(omega, n - 1, p), -1, p)
    rows = [[int(i == j) for j in range(n - 1)] + [-pow(omega, i, p) * inverse % p]
            for i in range(n - 1)]
    rows.append([0] * (n - 1) + [p])
    return rows


def integer_rows(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def reduce_rows(rows, delta):
    reduced, change = fmpz_mat(rows).lll(delta=delta, eta=.51, gram="exact", transform=True)
    assert abs(change.det()) == 1 and change * fmpz_mat(rows) == reduced
    return integer_rows(reduced)


def times_i(word):
    half = len(word) // 2
    return [-x for x in word[half:]] + word[:half]


def native_span(anchors, p, omega):
    generators = [v for a in anchors for v in (a, times_i(a))]
    matrix = fmpz_mat(generators).transpose()
    hnf, change = matrix.hnf(transform=True)
    rank = hnf.rank()
    if rank < len(generators):
        return []
    assert hnf == change * matrix and abs(change.det()) == 1
    # The rational column span in transformed coordinates is the first rank axes.
    basis = integer_rows(change.inv().transpose())[:rank]
    values = [evaluate(row, omega, p) for row in basis]
    if any(values):
        pivot = next(i for i, value in enumerate(values) if value)
        inverse = pow(values[pivot], -1, p)
        v = basis[pivot]
        basis = [[p * x for x in row] if j == pivot else
                 [a - (inverse * values[j] % p) * b for a, b in zip(row, v)]
                 for j, row in enumerate(basis)]
    assert all(evaluate(row, omega, p) == 0 for row in basis)
    return reduce_rows(basis, .99)


def gram_schmidt(rows):
    orthogonal = []
    lengths = []
    coefficients = []
    for row in rows:
        v = list(map(Fraction, row))
        projections = [sum(a * b for a, b in zip(row, w)) / length
                       for w, length in zip(orthogonal, lengths)]
        for w, scale in zip(orthogonal, projections):
            v = [a - scale * b for a, b in zip(v, w)]
        lengths.append(energy(v))
        assert lengths[-1] > 0
        orthogonal.append(v)
        coefficients.append(projections)
    return lengths, coefficients


def first_in_ball(rows, bound):
    lengths, projections = gram_schmidt(rows)
    coeff = [0] * len(rows)
    nodes = 0

    def visit(j, remaining):
        nonlocal nodes
        nodes += 1
        if j < 0:
            if any(coeff):
                return [sum(c * y for c, y in zip(coeff, column)) for column in zip(*rows)]
            return None
        shift = sum((coeff[i] * projections[i][j] for i in range(j + 1, len(rows))), Fraction(0))
        scale = shift.denominator
        squared_radius = remaining * scale**2 / lengths[j]
        radius = isqrt(squared_radius.numerator // squared_radius.denominator)
        lo = -((radius + shift.numerator) // scale)
        hi = (radius - shift.numerator) // scale
        for value in sorted(range(lo, hi + 1), key=lambda x: (abs(x * scale + shift.numerator), x)):
            coeff[j] = value
            hit = visit(j - 1, remaining - lengths[j] * (value + shift)**2)
            if hit is not None:
                return hit
        return None

    return visit(len(rows) - 1, Fraction(bound)), nodes


def modular_echelon(rows, p):
    if not rows:
        return [], []
    mat = [[v % p for v in row] for row in rows]
    pivots = []
    for j in range(len(mat[0])):
        k = len(pivots)
        pivot = next((i for i in range(k, len(mat)) if mat[i][j]), None)
        if pivot is None:
            continue
        mat[pivot], mat[k] = mat[k], mat[pivot]
        c = pow(mat[k][j], -1, p)
        mat[k] = [x * c % p for x in mat[k]]
        for i, row in enumerate(mat):
            if i != k and row[j]:
                a = row[j]
                mat[i] = [(v - a * x) % p for v, x in zip(row, mat[k])]
        pivots.append(j)
        if len(pivots) == len(mat):
            break
    return mat[:len(pivots)], pivots


def module_symbol(word, root, p, omega, lifted):
    if root != omega:
        return evaluate(word, root, p)
    value = evaluate(word, lifted, p * p)
    assert value % p == 0
    return value // p


def single_normal(rows, p):
    echelon, pivots = modular_echelon(rows, p)
    width = len(rows[0])
    if len(pivots) != width - 1:
        return len(pivots), None
    free = next(j for j in range(width) if j not in pivots)
    normal = [0] * width
    normal[free] = 1
    for row, j in zip(echelon, pivots):
        normal[j] = -row[free] % p
    return len(pivots), normal


def index_certificate(checks, p, coefficients):
    """Give a triangular basis of the simultaneous kernel in native product coordinates."""
    rows, pivots = modular_echelon(checks, p)
    rank = len(pivots)
    assert rank == len(checks)
    width = len(checks[0])
    kernel = []
    for j in range(width):
        v = [0] * width
        if j in pivots:
            v[j] = p
        else:
            v[j] = 1
            for row, pivot in zip(rows, pivots):
                v[pivot] = -row[j] % p
        assert not any(v[j + 1:])
        kernel.append(v)
    # The triangular index is p^rank, exactly the index of the modular system.
    assert prod(v[j] for j, v in enumerate(kernel)) == p**rank
    image = fmpz_mat(checks) * fmpz_mat(kernel).transpose()
    assert all(int(x) % p == 0 for row in image.tolist() for x in row)
    assert all(sum(x * y for x, y in zip(row, coefficients)) % p == 0 for row in checks)
    return {"native_product_rank": width, "independent_checks": rank, "index_power_of_p": rank}


def window_audit(anchors, leaf, word, base, p, omega):
    n = len(word)
    b = len(anchors) + 1
    lifted = pow(omega, p, p * p)
    assert lifted % p == omega and pow(lifted, n, p * p) == p * p - 1
    roots = [pow(omega, 2 * j + 1, p) for j in range(n)]
    def symbols(row):
        return {r: module_symbol(row, r, p, omega, lifted) for r in roots}
    anchors_mod = list(map(symbols, anchors))
    leaf_mod = list(map(symbols, leaf))
    word_mod = symbols(word)
    base_mod = list(map(symbols, base))
    counts = Counter()
    checks = []
    determinant_rows = []
    root_index = {r: i for i, r in enumerate(roots)}
    # For the characteristic-zero determinant rank, every slot is an ordinary
    # ring evaluation, including omega. This differs from the native module map.
    ordinary_anchors = [{r: evaluate(a, r, p) for r in roots} for a in anchors]
    # Unrestricted modular membership is genuinely broader than the field plane:
    # multiplying a native row outside that plane by p kills all module symbols.
    physical_span = [v for a in anchors for v in (a, times_i(a))]
    outside_index = next(i for i, row in enumerate(base)
                         if fmpz_mat(physical_span + [row]).rank() > len(physical_span))
    outside_word = [p * x for x in base[outside_index]]
    assert not any(symbols(outside_word).values())
    # For W=det(sigma^i u_j), column-Hadamard and arithmetic-geometric mean
    # across embeddings give |Norm W|^2 <= (b^b product q(u_j))^n.
    norm_bound_squared = (b**b * prod(energy(a) for a in anchors) * energy(word))**n
    needed = 1
    while p**(2 * needed) <= norm_bound_squared:
        needed += 1
    for root in roots:
        sites = [pow(root, 5**i, p) for i in range(b)]
        assert len(set(sites)) == b
        _, raw = single_normal([[v[r] for r in sites] for v in ordinary_anchors], p)
        det_row = [0] * n
        if raw is not None:
            for r, weight in zip(sites, raw):
                det_row[root_index[r]] = weight
        determinant_rows.append(det_row)
        ordinary = omega not in sites
        a = [[v[r] for r in sites] for v in anchors_mod]
        k, normal = single_normal(a, p)
        hit = len(modular_echelon(a + [[word_mod[r] for r in sites]], p)[1]) == k
        counts["windows"] += 1
        counts["rank_b_minus_one"] += int(k == b - 1)
        counts["word_agreement"] += int(hit)
        counts["ordinary_word_agreement"] += int(ordinary and hit)
        counts["entire_leaf_agreement"] += int(all(
            len(modular_echelon(a + [[v[r] for r in sites]], p)[1]) == k for v in leaf_mod))
        if normal is None or not ordinary or not hit or len(checks) >= needed:
            continue
        check = [normal[i] * v[r] % p for i, r in enumerate(sites) for v in base_mod]
        checks.append(check)

    # Recover conventional native HNF coordinates for the supplied physical word.
    last = word[-1] - sum(x * row[-1] for x, row in zip(word[:-1], base[:-1]))
    assert last % p == 0
    coefficients = word[:-1] + [last // p]
    rank_lower = len(modular_echelon(determinant_rows, p)[1])
    # Split evaluation is invertible. At full-rank windows the computed rows
    # are nonzero scalings of the actual reduced determinant rows. All minors
    # vanish in lower-rank windows. The Gaussian anchor span is in the kernel.
    assert rank_lower <= n - len(leaf)
    return {"counts": dict(counts), "window_size": b, "word_energy_cap": energy(word),
            "determinant_required_matches": needed,
            "ordinary_matches_force_global_span": counts["ordinary_word_agreement"] >= needed,
            "global_determinant_rank_lower_mod_p": rank_lower,
            "global_determinant_rank_upper_from_anchors": n - len(leaf),
            "compatible_outside_plane": {"native_basis_index_times_p": outside_index,
                                         "energy": energy(outside_word)},
            "twisted_filter": index_certificate(checks, p, coefficients * b) if checks else None}


def certify_through_three(n, p, omega):
    powers = [pow(omega, i, p) for i in range(n)]
    tested = 0
    native_hits = 0
    for weight in (1, 2, 3):
        for sites in combinations(range(n), weight):
            for signs in product((-1, 1), repeat=weight):
                tested += 1
                native_hits += int(sum(a * powers[i] for a, i in zip(signs, sites)) % p == 0)
    return {"signed_words_tested": tested, "nonzero_native_hits": native_hits}


def run(n=64, p=92801, omega=77597, pool=10, max_anchors=2, lower=True):
    if n < 8 or n & (n - 1) or p < 3 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("use a dyadic degree >= 8 and a split prime with a primitive order-2n root")
    if not (1 <= pool <= n and 1 <= max_anchors < n // 2):
        raise ValueError("invalid anchor pool or window size")
    omega %= p
    base = native_basis(n, p, omega)
    anchors = reduce_rows(base, .75)
    baseline = min(map(energy, anchors))
    ranked = sorted(range(n), key=lambda i: (energy(anchors[i]), i))[:pool]
    counts = {"candidate_charts": 0, "priced_charts": 0, "sphere_nodes": 0}
    record = {"n": n, "p": p, "omega": omega, "pool": pool, "max_anchors": max_anchors,
              "baseline": baseline, "counts": counts}
    for k in range(1, max_anchors + 1):
        for ids in combinations(ranked, k):
            counts["candidate_charts"] += 1
            generators = [anchors[i] for i in ids]
            leaf = native_span(generators, p, omega)
            if not leaf:
                continue
            counts["priced_charts"] += 1
            word, nodes = first_in_ball(leaf, baseline - 1)
            counts["sphere_nodes"] += nodes
            if word is None:
                continue
            while True:
                better, nodes = first_in_ball(leaf, energy(word) - 1)
                counts["sphere_nodes"] += nodes
                if better is None:
                    break
                word = better
            assert evaluate(word, omega, p) == 0
            physical = fmpz_mat([v for a in generators for v in (a, times_i(a))])
            gram = physical * physical.transpose()
            coeff = fmpz_mat([word]) * physical.transpose() * gram.inv()
            assert coeff * physical == fmpz_mat([word])
            record.update({"anchor_indices_zero_based": ids, "anchor_energies": list(map(energy, generators)),
                           "leaf_physical_rank": len(leaf), "exact_leaf_minimum": energy(word),
                           "word": word, "gaussian_coefficients_real_imag": list(map(str, coeff.tolist()[0])),
                           "direct_full_lll_099_minimum_row": min(map(energy, reduce_rows(base, .99))),
                           "rereduced_full_basis_minimum_row": min(map(energy, reduce_rows(anchors, .99))),
                           "windows": window_audit(generators, leaf, word, base, p, omega)})
            if lower:
                record["lower_check_through_three"] = certify_through_three(n, p, omega)
            return record
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=64)
    parser.add_argument("--p", type=int, default=92801)
    parser.add_argument("--omega", type=int, default=77597)
    parser.add_argument("--pool", type=int, default=10)
    parser.add_argument("--max-anchors", type=int, default=2)
    parser.add_argument("--skip-lower-check", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.pool, args.max_anchors,
                         not args.skip_lower_check), sort_keys=True))
