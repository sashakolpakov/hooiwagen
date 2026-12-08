"""Exact split-prime odd-syndrome list recovery. Run with python-flint 0.9.

Signed positions are exponents of a primitive 2n-th root, and block j contains
the exponents equal to j modulo d. The decoder knows the syndrome and menus.
The separate product enumeration in check_fixture is used only to score it.
"""

from collections import Counter, defaultdict
from itertools import product
from math import comb

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly


def syndrome(word, root, p, ell):
    return tuple(sum(pow(root, j * k, p) for j in word) % p
                 for k in range(1, 2 * ell, 2))


def reduced_basis(moments, d, p):
    """P(T)=E(T²)+T O(T²) gives O=F E modulo S^ell."""
    ell = len(moments)
    assert 2 * ell < p
    limit = 2 * ell + 1
    # T R' = R * 2 sum_k moments[k] T^(2k+1), R=P(-T)/P(T).
    coeff = [1]
    for j in range(1, limit):
        conv = sum(b * coeff[j - 2 * k - 1]
                   for k, b in enumerate(moments) if 2 * k + 1 <= j)
        coeff.append(2 * conv * pow(j, -1, p) % p)
    ratio = nmod_poly(coeff, p)
    odd = (1 - ratio).mul_low((1 + ratio).inverse_series_trunc(limit), limit)
    assert all(odd[j] == 0 for j in range(0, limit, 2))
    F = nmod_poly([int(odd[j]) for j in range(1, limit, 2)], p)
    S = nmod_poly([0, 1], p)
    zero = nmod_poly([], p)
    one = nmod_poly([1], p)
    basis = [(one, F), (zero, S**ell)]
    even_cap, odd_cap = d // 2, (d - 1) // 2
    shift = (0, even_cap - odd_cap)

    def pivot(column):
        return max((f.degree() + shift[i], i)
                   for i, f in enumerate(column) if f)

    while True:
        (d0, i0), (d1, i1) = map(pivot, basis)
        if i0 != i1:
            break
        short, long = (0, 1) if d0 <= d1 else (1, 0)
        dst, src = basis[long][i0], basis[short][i0]
        scale = int(dst.leading_coefficient()) * pow(int(src.leading_coefficient()), -1, p)
        multiple = (S ** (dst.degree() - src.degree())) * (scale % p)
        basis[long] = tuple(a - multiple * b for a, b in zip(basis[long], basis[short]))
    weights = tuple(even_cap - pivot(column)[0] for column in basis)
    det = basis[0][0] * basis[1][1] - basis[1][0] * basis[0][1]
    assert det == S**ell and sum(weights) == d - ell - 1
    return basis, weights


def labels(basis, menu, root, p):
    # Each entry (s, U, V) gives a projective direction (U:V). At z and
    # -z the same s receives distinct directions because the basis is invertible.
    points = []
    for j in sorted(menu):
        t = pow(root, -j, p)
        s = t * t % p
        g, h = ((int(e(s)) + t * int(o(s))) % p for e, o in basis)
        assert g or h
        points.append((s, h, -g % p))
    return points


def hasse_monomial(exponent, derivative, at, p):
    if derivative > exponent:
        return 0
    return comb(exponent, derivative) * pow(at, exponent - derivative, p) % p


def interpolation_shape(weights, a, point_count):
    total = sum(weights)
    gap = a * a - point_count * total
    assert gap > 0 and total > 0
    # The upper bound follows by evaluating the monomial count at
    # L=floor(m*a/total). Smaller feasible parameters save finite matrix work.
    for m in range(1, 2 + point_count * total // gap):
        conditions = point_count * comb(m + 1, 2)
        for L in range(m * a // total + 1):
            monomials = [(i, j) for j in range(L + 1)
                         for i in range(m * a - (L - j) * weights[0] - j * weights[1])]
            if len(monomials) > conditions:
                return m, L, monomials
    raise AssertionError("strict Johnson bound failed to supply interpolation shape")


def rational_factors(basis, weights, menu, root, p, a, stats):
    zero, one = nmod_poly([], p), nmod_poly([1], p)
    if min(weights) < 0:
        stats["forced-column trials"] += 1
        return [(one, zero)] * (weights[0] >= 0) + [(zero, one)] * (weights[1] >= 0)
    points = labels(basis, menu, root, p)
    if sum(weights) == 0:
        stats["constant-direction trials"] += 1
        return [(one * u, one * v) for _, u, v in points]
    m, L, monomials = interpolation_shape(weights, a, len(points))
    rows = []
    for s, u, v in points:
        # On U!=0 set Z=V/U, and at infinity use Z=U/V with center zero.
        z = v * pow(u, -1, p) % p if u else 0
        if u == 0:
            stats["infinite labels"] += 1
        for ds in range(m):
            for dz in range(m - ds):
                rows.append([hasse_monomial(i, ds, s, p)
                             * hasse_monomial(j if u else L - j, dz, z, p) % p
                             for i, j in monomials])
    matrix = nmod_mat(rows, p)
    null, dimension = matrix.nullspace()
    assert dimension >= 1
    ctx = nmod_mpoly_ctx.get(("S", "Z"), p)
    Q = ctx.from_dict({ij: int(null[k, 0]) for k, ij in enumerate(monomials)
                       if null[k, 0]})
    stats["interpolations"] += 1
    stats["max multiplicity"] = max(stats["max multiplicity"], m)
    stats["max rows"] = max(stats["max rows"], len(rows))
    stats["max columns"] = max(stats["max columns"], len(monomials))
    # This is dehomogenized Q(S,1,Z). Restore any factor U at infinity.
    directions = []
    if max(j for i, j in Q.to_dict()) < L:
        directions.append((zero, one))
    _, factors = Q.factor()
    for factor, _ in factors:
        terms = factor.to_dict()
        if max(j for i, j in terms) != 1:
            continue
        degree = max(i for i, j in terms)
        linear = nmod_poly([int(terms.get((i, 1), 0)) for i in range(degree + 1)], p)
        const = nmod_poly([int(terms.get((i, 0), 0)) for i in range(degree + 1)], p)
        directions.append((linear, -const))
    return directions


def decode(n, d, root, p, moments, menu, a, stats):
    basis, weights = reduced_basis(moments, d, p)
    assert a > 0 and a * a > len(menu) * sum(weights)
    result = set()
    for u, v in rational_factors(basis, weights, menu, root, p, a, stats):
        E, O = (u * basis[0][j] + v * basis[1][j] for j in range(2))
        if E[0] == 0 or E.degree() > d // 2 or O.degree() > (d - 1) // 2:
            continue
        # At normalized constant term 1 this is the original locator P.
        scale = pow(int(E[0]), -1, p)
        P = nmod_poly([scale * int((E, O)[j % 2][j // 2]) % p
                       for j in range(d + 1)], p)
        if P.degree() != d:
            continue
        exps = [j for j in range(2 * n) if P(pow(root, -j, p)) == 0]
        if len(exps) != d or len({j % d for j in exps}) != d:
            continue
        word = tuple(sorted(exps, key=lambda j: j % d))
        if len(set(word) & menu) >= a and syndrome(word, root, p, len(moments)) == moments:
            result.add(word)
    return result


def check_fixture(n, d, root, p, ell, masks, a):
    assert n % d == 0 and pow(root, n, p) == p - 1 and n & (n - 1) == 0
    menu = set().union(*masks)
    expected = defaultdict(set)
    universe = 0
    for word in product(*(range(j, 2 * n, d) for j in range(d))):
        universe += 1
        if sum(j in menu for j in word) >= a:
            expected[syndrome(word, root, p, ell)].add(word)
    sizes, stats = Counter(), Counter()
    for b in product(range(p), repeat=ell):
        found = decode(n, d, root, p, b, menu, a, stats)
        assert found == expected[b], (b, found, expected[b])
        sizes[len(found)] += 1
    print(f"n={n} p={p} d={d} ell={ell} options={len(menu)} agreements={a}")
    print(f"  physical words={universe}, syndromes={p**ell}, list size:count={dict(sorted(sizes.items()))}")
    print("  " + ", ".join(f"{k}={v}" for k, v in sorted(stats.items())))
    return expected


if __name__ == "__main__":
    masks = ((0, 1, 2, 3), (0, 13, 2, 11))
    table = check_fixture(8, 4, 3, 17, 2, masks, 3)
    competing = sorted(table[13, 5])
    assert competing == [(0, 1, 14, 11), (8, 13, 2, 3)]
    distances = [[2 * sum(i != j for i, j in zip(word, mask)) for mask in masks]
                 for word in competing]
    assert distances == [[4, 4], [4, 4]]
    print(f"  syndrome (13, 5): {competing}, Lee distances to the two masks={distances}")
    check_fixture(4, 2, 2, 17, 1, ((0, 1), (4, 3)), 1)
