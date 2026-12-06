"""A two-slot affine Fourier source with a uniform complement-energy mixture."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from flint import arb, ctx, fmpz_mat


def center(value, p):
    return (value + p // 2) % p - p // 2


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def gauss_first(p, root):
    a, b = (p, 0), (-center(root, p), 1)
    while True:
        if dot(b, b) < dot(a, a):
            a, b = b, a
        multiple = (2 * dot(a, b) + dot(a, a)) // (2 * dot(a, a))
        if not multiple:
            return a
        b = tuple(y - multiple * x for x, y in zip(a, b))


def shell_counts(sites, cap):
    rows = [[1] + [0] * cap]
    for _ in range(sites):
        previous = rows[-1]
        rows.append([previous[e] + 2 * sum(previous[e - j*j]
                                            for j in range(1, isqrt(e) + 1))
                     for e in range(cap + 1)])
    return rows[-1]


def weight_bounds(width, cap, p):
    """Dyadic enclosures of squared single-coordinate Fourier factors."""
    ctx.prec = 192
    scale = 1 << 96
    bounds = [(Fraction(1), Fraction(1))]
    for value in range(1, isqrt(cap) + 1):
        angle = arb.pi() * value / p
        factor = ((width * angle).sin() / (width * angle.sin()))**2
        lo = int((scale * factor.lower()).floor().unique_fmpz())
        hi = int((scale * factor.upper()).ceil().unique_fmpz())
        bounds.append((Fraction(lo, scale), Fraction(hi, scale)))
    return bounds


def orbit_floor(n, cap, shell, weights):
    """Minimize the sum over all n/2 opposite pairs before a minimum is known."""
    lowers = [weight[0] for weight in weights]
    candidates = []
    visits = 0
    for e in range(1, cap + 1):
        # Each pair contributes a cost depending on its two absolute digits.
        terms = []
        for a in range(isqrt(e) + 1):
            for b in range(a, isqrt(e - a*a) + 1):
                energy = a*a + b*b
                terms.append((energy, lowers[a] * lowers[b] / shell[e - energy]))
        current = {0: Fraction(0)}
        for _ in range(n // 2):
            updated = {}
            for used, total in current.items():
                for energy, term in terms:
                    budget = used + energy
                    if budget <= e:
                        visits += 1
                        value = total + term
                        if budget not in updated or value < updated[budget]:
                            updated[budget] = value
            current = updated
        candidates.append(current[e])
    return min(candidates), visits


def independent_ground_audit(h, p):
    sites = len(h)
    lookup = {(sign * value) % p: (i, sign)
              for i, value in enumerate(h) for sign in (-1, 1)}
    # Distinct nonzero signed powers exclude energies one and two.
    assert len(lookup) == 2 * sites and 0 not in lookup
    ground = set()
    tests = 0
    for i, j in combinations(range(sites), 2):
        for a, b in product((-1, 1), repeat=2):
            tests += 1
            found = lookup.get((-a*h[i] - b*h[j]) % p)
            if found is None or found[0] <= j:
                continue
            k, c = found
            v = [0] * sites
            v[i], v[j], v[k] = a, b, c
            ground.add(tuple(v))
    representative = next(iter(ground))
    orbit = set()
    for _ in range(2 * sites):
        orbit.add(representative)
        representative = (-representative[-1], *representative[:-1])
    assert orbit == ground
    return ground, tests


def main():
    n, p, omega = 64, 65537, 13987
    h = [pow(omega, j, p) for j in range(n)]
    assert pow(omega, n, p) == p - 1
    root = h[n // 2]
    a = gauss_first(p, root)
    a1, a2 = a
    strict = (p - 1) // (2 * (abs(a1) + abs(a2)))
    width = 2 * strict + 1
    assert dot(a, a) == p and (a1 + root * a2) % p == 0 and width == 255
    assert strict * (abs(a1) + abs(a2)) < p / 2
    # Test A^{-1} center(Av) = d on the corners and both centers of the box.
    decoder_checks = 0
    for d0, d1, t in product((-strict, -1, 0, strict), repeat=3):
        v0, v1 = (d0 + t) % p, (d1 + t * root) % p
        s0 = center(a1 * v0 + a2 * v1, p)
        s1 = center(-a2 * v0 + a1 * v1, p)
        assert (a1*s0 - a2*s1, a2*s0 + a1*s1) == (p*d0, p*d1)
        assert (v0 - d0) % p == t % p
        decoder_checks += 1

    binomial_cap = min(1 + center(h[i], p)**2 for i in range(1, n))
    basis = [[0] * n for _ in range(n)]
    basis[0][0] = p
    for i in range(1, n):
        basis[i][0], basis[i][i] = (-h[i]) % p, 1
    rows = fmpz_mat(basis).lll().tolist()
    lll_norms = [sum(int(v)**2 for v in row) for row in rows]
    lll_cap = min(lll_norms)
    assert (binomial_cap, lll_cap) == (5, 3)
    print(f"Gaussian row={a}, strict half-width={strict}, decoder checks={decoder_checks}")
    print(f"binomial cap={binomial_cap}; ordinary LLL cap={lll_cap} ({lll_norms.count(lll_cap)} rows)")
    settings = []
    for cap in (binomial_cap, lll_cap):
        shell = shell_counts(n - 2, cap)
        weights = weight_bounds(width, cap, p)
        raw_floor, work = orbit_floor(n, cap, shell, weights)
        floor = Fraction(4 * width**2, p * (cap + 1)) * raw_floor
        print(f"cap {cap}: {shell=}, {work} pair transitions, floor {float(floor):.14g}")
        settings.append((cap, shell, weights))

    ground, joins = independent_ground_audit(h, p)
    by_type = Counter(sum(bool(x) for x in (v[0], v[n//2])) for v in ground)
    assert by_type == {0: 120, 1: 4, 2: 4}
    print(f"audit: {joins} signed pair lookups, {len(ground)} minima in one orbit;"
          f" active-slot counts {dict(sorted(by_type.items()))}")
    for cap, shell, weights in settings:
        lo = hi = direct = Fraction(0)
        for v in ground:
            u, w = v[0], v[n // 2]
            e = dot(v, v) - u*u - w*w
            assert sum(v[j]*h[j] for j in range(n)) % p == 0
            base = Fraction(1, (cap + 1) * shell[e])
            direct += base
            lo += base * Fraction(width**2, p) * weights[abs(u)][0] * weights[abs(w)][0]
            hi += base * Fraction(width**2, p) * weights[abs(u)][1] * weights[abs(w)][1]
        assert hi - lo < Fraction(1, 1 << 90)
        print(f"cap {cap}: ground probability {float(lo):.14g} (interval width <2^-90);"
              f" direct two-slot completion {float(direct):.14g}")


if __name__ == "__main__":
    main()
