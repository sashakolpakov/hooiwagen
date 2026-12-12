"""Find the largest set of split roots sharing one projective predictor.

Run with python3 experiments/common_predictor_agreement.py. The selector
uses row spans and a short polynomial curve in each winning nullspace.
Only the independent fixture checker enumerates projective scalars.
"""

from dataclasses import dataclass
from itertools import combinations, product


@dataclass(frozen=True)
class Site:
    root: int
    target: tuple
    left: tuple
    right: tuple
    row: tuple


def sites(n, p, omega, target, predictors):
    """A predicted line contains either a nonzero target pair or the zero pair."""
    assert pow(omega, n, p) == p - 1
    result = []
    for j in range(n):
        root = pow(omega, 2*j + 1, p)
        shift = pow(root, 5, p)
        x, y = target(root) % p, target(shift) % p
        left = tuple(g(root) % p for g in predictors)
        right = tuple(g(shift) % p for g in predictors)
        row = tuple((a*y - b*x) % p for a, b in zip(left, right))
        result.append(Site(root, (x, y), left, right, row))
    return result


def matching(data, coeffs, p):
    matches = []
    for site in data:
        a = sum(u*v for u, v in zip(site.left, coeffs)) % p
        b = sum(u*v for u, v in zip(site.right, coeffs)) % p
        x, y = site.target
        if (a or b) and (a*y - b*x) % p == 0:
            matches.append(site.root)
    return tuple(matches)


def rref(rows, dim, p):
    basis = [tuple(row) for row in rows]
    rank = 0
    for j in range(dim):
        pivot = next((i for i in range(rank, len(basis)) if basis[i][j]), None)
        if pivot is None:
            continue
        basis[rank], basis[pivot] = basis[pivot], basis[rank]
        inv = pow(basis[rank][j], -1, p)
        new = tuple(v*inv % p for v in basis[rank])
        for i, row in enumerate(basis):
            if i != rank and row[j]:
                basis[i] = tuple((a - row[j]*b) % p for a, b in zip(row, new))
        basis[rank] = new
        rank += 1
    return tuple(basis[:rank])


def annihilator(basis, dim, p):
    pivots = {next(i for i, x in enumerate(row) if x): row for row in basis}
    result = []
    for free in range(dim):
        if free not in pivots:
            v = [0]*dim
            v[free] = 1
            for pivot, row in pivots.items():
                v[pivot] = -row[free] % p
            result.append(tuple(v))
    return result


def vanishes_on(row, vectors, p):
    return all(sum(a*b for a, b in zip(row, v)) % p == 0 for v in vectors)


def best_predictor(data, dim, p):
    """The matched rows of any nonzero scalar span at most dim-1 dimensions.

    Its matches are eligible for that span. Conversely the nullspace curve
    realizes every eligible site together, giving an optimal certificate.
    """
    assert dim >= 1 and len(data)*(dim - 1) < p
    best, winning_null = -1, None
    seen = set()
    for size in range(dim):
        for chosen in combinations(data, size):
            span = rref((site.row for site in chosen), dim, p)
            if span in seen:
                continue
            seen.add(span)
            null = annihilator(span, dim, p)
            count = sum(vanishes_on(site.row, null, p)
                        and not (vanishes_on(site.left, null, p)
                                 and vanishes_on(site.right, null, p))
                        for site in data)
            if count > best:
                best, winning_null = count, null

    # A nonzero restricted feature excludes at most k-1 curve parameters.
    k = len(winning_null)
    for s in range(1 + best*(k - 1)):
        powers = [pow(s, j, p) for j in range(k)]
        c = tuple(sum(a*b for a, b in zip(column, powers)) % p
                  for column in zip(*winning_null))
        result = matching(data, c, p)
        if len(result) == best:
            return c, result, len(seen), s + 1
    raise AssertionError("the nullspace curve missed its eligible sites")


def exhaustive_max(data, dim, p):
    best = 0
    for leading in range(dim):
        for tail in product(range(p), repeat=dim - leading - 1):
            c = (0,)*leading + (1,) + tail
            best = max(best, len(matching(data, c, p)))
    return best


def replay(name, data, p, dim):
    c, roots, span_count, trials = best_predictor(data, dim, p)
    assert any(c) and roots == matching(data, c, p)
    assert len(roots) == exhaustive_max(data, dim, p)
    single = max(len(matching(data, tuple(int(i == j) for i in range(dim)), p))
                 for j in range(dim))
    print(f"PASS {name}: agreement={len(roots)}/{len(data)}, best column={single}, "
          f"c={c}, spans={span_count}, curve trials={trials}")
    return len(roots), single


def check_split_prime_pair():
    n, p, omega = 128, 4294968833, 3579871529

    def word(positive, negative):
        return lambda x: (sum(pow(x, j, p) for j in positive)
                          - sum(pow(x, j, p) for j in negative)) % p

    anchors = (word((0, 1, 2, 23, 74), (3, 9, 10, 12)),
               word((2, 27, 96), (0, 1, 7, 16, 20)))
    target = word((45, 58), (90, 94, 108, 109))
    assert target(omega) == 0 and all(g(omega) == 0 for g in anchors)
    for shift in range(n):
        data = sites(n, p, omega, lambda x: pow(x, shift, p)*target(x), anchors)
        nonzero_rows = [(u, v) for s in data for u, v in (s.row,) if u or v]
        directions = {None if not v else u*pow(v, -1, p) % p
                      for u, v in nonzero_rows}
        # A scalar can annihilate both zero rows and at most one other row.
        assert len(data) == n and len(nonzero_rows) == len(directions) == n-2
        assert any(len(matching(data, (v, -u), p)) == 3 for u, v in nonzero_rows)
    print("PASS degree 128: exact maximum 3/128 for every rotation of the energy-six word")


if __name__ == "__main__":
    n, p, omega = 8, 17, 3
    f = lambda x: x - omega
    g = lambda x: x*f(x)
    h = lambda x: (1-x)*f(x)
    data = sites(n, p, omega, f, (g, g, h))
    assert matching(data, (1, p-1, 0), p) == ()  # Duplicate columns cancel.
    assert replay("dependent columns", data, p, 3) == (8, 2)

    cut = pow(omega, 3, p)
    masked = lambda x: f(x)*(x-cut)*(x-pow(cut, 5, p))
    data = sites(n, p, omega, f, (masked, g, lambda x: x**3*f(x)))
    site = next(s for s in data if s.root == cut)
    assert site.row[0] == site.left[0] == site.right[0] == 0
    assert cut not in matching(data, (1, 0, 0), p)
    assert replay("zero predicted pair", data, p, 3) == (4, 2)

    zero_target_data = sites(n, p, omega, lambda x: f(x)*(x-pow(omega, 5, p)),
                             (lambda x: 1,))
    assert omega in matching(zero_target_data, (1,), p)
    check_split_prime_pair()
