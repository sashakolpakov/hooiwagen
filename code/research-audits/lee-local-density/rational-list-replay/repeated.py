"""Repeated roots in split odd-syndrome recovery, with and without jet labels."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly

from check import interpolation_shape, rational_factors, reduced_basis


def branch_series(basis, t0, precision, p):
    """Write the local target in a finite projective chart at S=t0^2+X."""
    X = nmod_poly([0, 1], p)
    S = X + t0 * t0
    # t^2=S with specified constant t0, which is nonzero.
    t = [t0]
    for j in range(1, precision):
        cross = sum(t[i] * t[j - i] for i in range(1, j))
        t.append(((j == 1) - cross) * pow(2 * t0, -1, p) % p)
    t = nmod_poly(t, p)
    assert (t*t - S).truncate(precision) == 0
    lhs = [(e.compose(S) + t.mul_low(o.compose(S), precision)).truncate(precision)
           for e, o in basis]
    invert_chart = lhs[1][0] == 0
    numerator, denominator = lhs[::-1] if invert_chart else lhs
    assert denominator[0]
    return invert_chart, (-numerator).mul_low(denominator.inverse_series_trunc(precision), precision)


def jet_directions(basis, weights, menu, root, p, a, stats):
    if min(weights) < 0 or sum(weights) == 0 or max(menu.values()) == 1:
        # The original decoder already handles constant directions and distinct
        # point labels. The labels are supplied once each in those branches.
        return rational_factors(basis, weights, set(menu), root, p, a, stats)
    m, L, monomials = interpolation_shape(weights, a, menu.total())
    X = nmod_poly([0, 1], p)
    rows = []
    for exponent, multiplicity in menu.items():
        t0 = pow(root, -exponent, p)
        precision = m * multiplicity
        invert, branch = branch_series(basis, t0, precision, p)
        s = X + t0*t0
        one = nmod_poly([1], p)
        branch_powers, s_powers = [one], [one]
        for _ in range(L):
            branch_powers.append(branch_powers[-1].mul_low(branch, precision))
        for _ in range(max(i for i, j in monomials)):
            s_powers.append(s_powers[-1].mul_low(s, precision))
        for h in range(m):
            # In Q(S,branch(S)+Z), the Z^h coefficient must vanish through
            # order multiplicity*(m-h). A root of order k<=multiplicity
            # then contributes at least m*k after substitution.
            width = multiplicity * (m - h)
            block = [[] for _ in range(width)]
            for i, j in monomials:
                power = L - j if invert else j
                coeff = s_powers[i] * 0
                if power >= h:
                    coeff = s_powers[i].mul_low(branch_powers[power-h], width) * (comb(power, h) % p)
                for order in range(width):
                    block[order].append(int(coeff[order]))
            rows.extend(block)
    assert len(rows) == menu.total() * comb(m + 1, 2)
    kernel, dimension = nmod_mat(rows, p).nullspace()
    assert dimension
    ctx = nmod_mpoly_ctx.get(("S", "Z"), p)
    Q = ctx.from_dict({ij: int(kernel[i, 0]) for i, ij in enumerate(monomials) if kernel[i, 0]})
    zero, one = nmod_poly([], p), nmod_poly([1], p)
    candidates = [(zero, one)] if max(j for i, j in Q.to_dict()) < L else []
    for factor, _ in Q.factor()[1]:
        terms = factor.to_dict()
        if max(j for i, j in terms) == 1:
            size = max(i for i, j in terms) + 1
            const, linear = (nmod_poly([int(terms.get((i, j), 0)) for i in range(size)], p)
                             for j in (0, 1))
            candidates.append((linear, -const))
    stats["jet interpolations"] += 1
    stats["max jet precision"] = max(stats["max jet precision"], m * max(menu.values()))
    return candidates


def decode(n, d, root, p, b, menu, a, stats):
    basis, weights = reduced_basis(b, d, p)
    assert a > 0 and a*a > menu.total() * sum(weights)
    exponents = {pow(root, -j, p): j for j in range(2*n)}
    found = set()
    for u, v in jet_directions(basis, weights, menu, root, p, a, stats):
        E, O = (u*basis[0][k] + v*basis[1][k] for k in range(2))
        if not E[0] or E.degree() > d // 2 or O.degree() > (d-1) // 2:
            continue
        P = nmod_poly([int((E, O)[j % 2][j // 2]) for j in range(d+1)], p)
        if P.degree() != d:
            continue
        word = []
        for r, power in P.roots():
            if int(r) in exponents:
                word.extend([exponents[int(r)]] * power)
        if len(word) != d or any(j + n in word for j in word):
            continue
        if (Counter(word) & menu).total() < a:
            continue
        moments = tuple(sum(pow(root, j*k, p) for j in word) % p
                        for k in range(1, 2*len(b), 2))
        if moments == b:
            found.add(tuple(sorted(word)))
    return found


def independent_truth(n, d, root, p, ell, menu, a):
    # Aggregate repetitions as signed integer coefficients. Evaluate the
    # resulting physical word at the check sites by Horner's rule.
    table = defaultdict(set)
    universe = 0
    for word in combinations_with_replacement(range(2*n), d):
        coeff = [0]*n
        for j in word:
            coeff[j % n] += 1 if j < n else -1
        if sum(map(abs, coeff)) != d:
            continue
        universe += 1
        if (Counter(word) & menu).total() < a:
            continue
        moments = []
        for k in range(1, 2*ell, 2):
            value = 0
            for c in reversed(coeff):
                value = (value * pow(root, k, p) + c) % p
            moments.append(value)
        table[tuple(moments)].add(word)
    return table, universe


def verify(n, d, root, ell, opts, a, selected=None):
    p = 17
    menu = Counter(opts)
    table, universe = independent_truth(n, d, root, p, ell, menu, a)
    stats, sizes = Counter(), Counter()
    tested = selected if selected is not None else product(range(p), repeat=ell)
    for b in tested:
        found = decode(n, d, root, p, b, menu, a, stats)
        assert found == table[b], (b, found, table[b])
        sizes[len(found)] += 1
    print(f"n={n}, d={d}, ell={ell}, W={d-ell-1}, menu={list(opts)}, a={a}: "
          f"{universe} physical words, {sum(sizes.values())} syndromes, lists={dict(sorted(sizes.items()))}")
    print("  " + ", ".join(f"{k}={v}" for k, v in sorted(stats.items())))
    return table


def verify_ball():
    # Over Z^8 the nonzero ball of squared radius four consists of signed
    # squarefree words on up to four sites, and the 16 signed doubled axes.
    n, p, root, ell = 8, 17, 3, 3
    menu = Counter(range(2*n))
    expected = defaultdict(set)
    words = [(j, j) for j in range(2*n)]
    for weight in range(1, 5):
        for support in combinations(range(n), weight):
            for shifts in product((0, n), repeat=weight):
                words.append(tuple(sorted(j + k for j, k in zip(support, shifts))))
    for word in words:
        physical = [word.count(j) - word.count(n+j) for j in range(n)]
        b = []
        for k in (1, 3, 5):
            site, value = pow(root, k, p), 0
            for coefficient in reversed(physical):
                value = (value * site + coefficient) % p
            b.append(value)
        expected[tuple(b)].add(word)
    sizes, stats = Counter(), Counter()
    for b in product(range(p), repeat=ell):
        found = set()
        for lee_weight in range(1, 5):
            candidates = decode(n, lee_weight, root, p, b, menu, 1, stats)
            found.update(w for w in candidates if sum(k*k for k in Counter(w).values()) <= 4)
        assert found == expected[b], (b, found, expected[b])
        sizes[len(found)] += 1
    print(f"n=8, ell=3, full nonzero Euclidean ball through 4: {len(words)} "
          f"physical words, {p**ell} syndromes, lists={dict(sorted(sizes.items()))}")
    print("  " + ", ".join(f"{k}={v}" for k, v in sorted(stats.items())))


if __name__ == "__main__":
    table = verify(8, 4, 3, 2, (0, 0, 0, 8, 8, 1), 3)
    assert table[11, 5] == {(0, 0, 0, 10), (1, 3, 8, 8)}
    print(f"  competing multisets at (11,5): {sorted(table[11, 5])}")
    selected = [(8, 6), (4, 1), (0, 0), (0, 1), (1, 1), (1, 0)]
    ordinary = verify(4, 4, 2, 2, tuple(range(8)), 3, selected)
    assert ordinary[8, 6] == {(0, 0, 1, 2)}
    print(f"  ordinary point interpolation at (8,6): {sorted(ordinary[8, 6])}")
    verify(4, 3, 2, 2, tuple(range(8)), 1)
    verify_ball()
