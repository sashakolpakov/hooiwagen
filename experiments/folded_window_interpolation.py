"""List all affordable native words meeting a noisy collection of affine windows.

The finite replay uses the foreign origin X and the Gaussian direction 1.
The default split prime has the small root 4. One affine offset is corrupted
after the predictions are built. Only the number of required matches enters
the decoder. The interpolation step uses certified exact LLL output.
"""
import argparse
import json
from math import isqrt

from flint import fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, integer_rows, modular_echelon, native_basis, reduce_rows


def interpolation_basis(n, p, normals):
    width = len(normals[0][1])
    size = n * width
    checks = []
    for root, normal in normals:
        pivot = next(j for j, x in enumerate(normal) if x % p)
        powers = [pow(root, i, p) for i in range(n)]
        for j in range(width):
            if j == pivot:
                continue
            row = [0] * size
            row[n*j:n*(j+1)] = [normal[pivot] * a % p for a in powers]
            row[n*pivot:n*(pivot+1)] = [-normal[j] * a % p for a in powers]
            checks.append(row)
    rows, pivots = modular_echelon(checks, p)
    assert len(pivots) == len(checks)
    basis = []
    for j in range(size):
        row = [0] * size
        row[j] = p if j in pivots else 1
        if j not in pivots:
            for eq, i in zip(rows, pivots):
                row[i] = -eq[j] % p
        assert not any(row[j + 1:])
        basis.append(row)
    # Lower triangular row basis with diagonal index p^rank and kernel containment.
    mat = fmpz_mat(basis)
    check_image = fmpz_mat(checks) * mat.transpose()
    assert all(int(x) % p == 0 for row in check_image.tolist() for x in row)
    return mat, len(pivots)


def window_sites(root, b, p):
    sites = [root]
    for _ in range(b - 1):
        sites.append(pow(sites[-1], 5, p))
    return sites


def matches(word, p, normals):
    b = len(normals[0][1]) - 1
    count = 0
    for root, normal in normals:
        vals = [evaluate(word, s, p) for s in window_sites(root, b, p)]
        count += int((normal[-1] + sum(x * y for x, y in zip(vals, normal))) % p == 0)
    return count


def skew_matrix(c, n):
    # The j-th block acts by multiplication by c_j after sigma^j.
    b = len(c) // n - 1
    mat = [[0] * n + [-c[b * n + i]] for i in range(n)]
    twist = 1
    for j in range(b):
        for i in range(n):
            for k, x in enumerate(c[j*n:(j+1)*n]):
                power = (twist * i + k) % (2 * n)
                mat[power % n][i] += x if power < n else -x
        twist = twist * 5 % (2 * n)
    return mat


def price_affine(matrix, B, p, omega, normals, t):
    n = len(matrix)
    echelon, denominator, rank = fmpz_mat(matrix).rref()
    rows = integer_rows(echelon)[:rank]
    denominator = int(denominator)
    pivot = [next(i for i, x in enumerate(row) if x) for row in rows]
    if n in pivot:
        return {"inconsistent": True, "grid_nodes": 0, "words": []}
    free = [j for j in range(n) if j not in pivot]
    b = len(normals[0][1]) - 1
    assert len(free) <= 2 * (b - 1)
    word = [0] * n
    nodes = 0
    exact_hits = []
    native_points = 0

    def walk(level, used):
        nonlocal nodes, native_points
        nodes += 1
        if level < len(free):
            j = free[level]
            radius = isqrt(B - used)
            for v in range(-radius, radius + 1):
                word[j] = v
                walk(level + 1, used + v*v)
            return
        for row, j in zip(rows, pivot):
            numerator = row[-1] - sum(row[k] * word[k] for k in free)
            if numerator % denominator:
                return
            word[j] = numerator // denominator
        q = energy(word)
        if not 0 < q <= B or evaluate(word, omega, p):
            return
        assert all(sum(x * y for x, y in zip(row, word)) == row[-1] for row in matrix)
        native_points += 1
        agreement = matches(word, p, normals)
        if agreement >= t:
            exact_hits.append((q, word.copy(), agreement))

    walk(0, 0)
    return {"inconsistent": False, "physical_direction_dimension": len(free),
            "grid_nodes": nodes, "native_points_in_leaf": native_points, "words": sorted(exact_hits)}


def decode(n, p, omega, B, t, normals):
    if n < 4 or n & (n - 1) or p < 3 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("expected dyadic n and an order-2n root at an odd split prime")
    if not normals or not 1 <= t <= len(normals) or B < 1:
        raise ValueError("invalid energy or agreement threshold")
    omega %= p
    b = len(normals[0][1]) - 1
    if not 2 <= b <= n // 2:
        raise ValueError("invalid window length")
    roots = set()
    for root, normal in normals:
        if (not 0 < root < p or root in roots or pow(root, n, p) != p - 1 or len(normal) != b + 1
                or not any(v % p for v in normal[:-1]) or omega in window_sites(root, b, p)):
            raise ValueError("expected distinct ordinary native windows and proper affine normals")
        roots.add(root)
    basis, index_exponent = interpolation_basis(n, p, normals)
    reduced, change = basis.lll(delta=.99, eta=.51, gram="exact", transform=True)
    assert abs(change.det()) == 1 and change * basis == reduced
    rows = integer_rows(reduced)
    eligible = [v for v in rows if p**(2*t) > ((b*B + 1) * energy(v))**n]
    result = {"lattice_rank": len(rows), "index_power_of_p": index_exponent,
              "lll_rows_checked": len(rows), "eligible_rows": len(eligible), "t": t, "cap": B}
    if not eligible:
        return {**result, "certified": False}
    c = min(eligible, key=energy)
    for root, normal in normals:
        values = [evaluate(c[n*j:n*(j+1)], root, p) for j in range(b + 1)]
        assert len(modular_echelon([normal, values], p)[1]) == 1
    return {**result, "certified": True, "coefficient_squared_norm": energy(c),
            "coefficients": [c[n*j:n*(j+1)] for j in range(b + 1)],
            "leaf": price_affine(skew_matrix(c, n), B, p, omega, normals, t)}


def corrupt_offsets(normals, p, corrupt, offset):
    if not 0 <= corrupt <= len(normals) or not 0 <= offset < len(normals):
        raise ValueError("invalid corruption count or offset")
    bad = {normals[(offset + i) % len(normals)][0] for i in range(corrupt)}
    changed = [(root, row[:-1] + [(row[-1] + int(root in bad)) % p]) for root, row in normals]
    return changed, sorted(bad)


def foreign_origin_predictions(n, p, omega, corrupt, offset):
    # For x in X+Q(i), sigma x-x = X^5-X. This origin X is outside native P.
    roots = [pow(omega, 2*j + 1, p) for j in range(n)]
    normals = [(r, [-1, 1, r - pow(r, 5, p)]) for r in roots
               if omega % p not in window_sites(r, 2, p)]
    return corrupt_offsets(normals, p, corrupt, offset)


def anchor_predictions(n, p, omega, indices, corrupt, offset):
    # The affine line has the given origin row and the Gaussian span of the
    # direction row. Obtaining useful indices is a separate search.
    if any(i < 0 or i >= n for i in indices) or indices[0] == indices[1]:
        raise ValueError("expected two distinct native basis-row indices")
    rows = reduce_rows(native_basis(n, p, omega), .75)
    origin, direction = (rows[i] for i in indices)
    normals = []
    for j in range(n):
        root = pow(omega, 2*j + 1, p)
        first, second = window_sites(root, 2, p)
        if omega % p in (first, second):
            continue
        a, b = evaluate(direction, second, p), -evaluate(direction, first, p)
        if not (a or b):
            continue
        c = -a * evaluate(origin, first, p) - b * evaluate(origin, second, p)
        normals.append((root, [a % p, b % p, c % p]))
    changed, bad = corrupt_offsets(normals, p, corrupt, offset)
    return changed, bad, min(map(energy, rows)) - 1


def exhaustive(n, p, omega, bound, required, normals):
    # Cross-check the original coefficient ball by monomial dot products.
    native_weights = [pow(omega, i, p) for i in range(n)]
    equations = []
    for root, normal in normals:
        coefficients = [sum(h * pow(root, 5**j * i, p)
                            for j, h in enumerate(normal[:-1])) % p for i in range(n)]
        equations.append((coefficients, normal[-1]))
    word = [0] * n
    checked = 0
    native_count = 0
    native_minimum = None
    answers = []

    def visit(i, used):
        nonlocal checked, native_minimum, native_count
        if i == n:
            if not used:
                return
            checked += 1
            if sum(x * a for x, a in zip(word, native_weights)) % p:
                return
            native_count += 1
            native_minimum = used if native_minimum is None else min(native_minimum, used)
            hits = sum((sum(x * a for x, a in zip(word, coeffs)) + c) % p == 0
                       for coeffs, c in equations)
            if hits >= required:
                answers.append((used, word.copy(), hits))
            return
        radius = isqrt(bound - used)
        for a in range(-radius, radius + 1):
            word[i] = a
            visit(i + 1, used + a*a)

    visit(0, 0)
    return sorted(answers), {"nonzero_words_tested": checked, "native_count": native_count,
                             "native_minimum_through_cap": native_minimum,
                             "number_meeting_threshold": len(answers)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--p", type=int, default=65537)
    parser.add_argument("--omega", type=int, default=4)
    parser.add_argument("--bound", type=int)
    parser.add_argument("--anchor-rows", type=int, nargs=2, metavar=("ORIGIN", "DIRECTION"),
                        help="use this pair of .75-LLL rows for the affine predictions")
    parser.add_argument("--corrupt", type=int, default=1)
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--required", type=int)
    parser.add_argument("--skip-exhaustive", action="store_true")
    args = parser.parse_args()
    n, p, omega = args.n, args.p, args.omega
    if args.anchor_rows is None:
        normals, bad = foreign_origin_predictions(n, p, omega, args.corrupt, args.offset)
        default_bound = 17
    else:
        normals, bad, default_bound = anchor_predictions(n, p, omega, args.anchor_rows,
                                                        args.corrupt, args.offset)
    bound = default_bound if args.bound is None else args.bound
    required = args.required if args.required is not None else len(normals) - len(bad)
    record = decode(n, p, omega, bound, required, normals)
    record.update({"n": n, "p": p, "omega": omega, "ordinary_starts": len(normals),
                   "corrupted_starts": bad, "anchor_rows": args.anchor_rows})
    if not args.skip_exhaustive:
        words, record["exhaustive"] = exhaustive(n, p, omega, bound, required, normals)
        if record["certified"]:
            assert words == record["leaf"]["words"]
    print(json.dumps(record, sort_keys=True))


if __name__ == "__main__":
    main()
