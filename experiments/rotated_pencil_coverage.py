"""Check all two-row rational pencils by a finite local invariant."""

from itertools import combinations, product
from math import comb
from flint import fmpz, fmpz_poly, fmpz_mod_poly_ctx

n, p, omega = 32, 133121, 59108


def small_prime_panels(n, p, threshold):
    """List physical coefficient ideals with g(PQ) >= 5*threshold/8."""
    panels = []
    for prime in range(3, n + 1, 2):
        if not fmpz(prime).is_prime() or prime == p:
            continue
        residue = fmpz_mod_poly_ctx(prime)
        for factor, _ in (residue.gen() ** n + 1).factor()[1]:
            norm = prime ** factor.degree()
            if norm <= n * n and (5 * threshold) ** n <= 8**n * (p * norm) ** 2:
                panels.append((prime, tuple(map(int, factor.coeffs()))))
    return panels


panels = small_prime_panels(n, p, 5)
ell = 31
f = [int(i in (0, 2, 15)) - int(i in (1, 4)) for i in range(n)]
X = fmpz_poly([0, 1])
cyclo = X**n + 1
Fp = fmpz_mod_poly_ctx(p)
native_factor = (Fp.gen() ** n + 1).gcd(Fp(f))
assert native_factor.degree() == 1
assert omega == -int(native_factor[0]) % p
assert pow(omega, n, p) == p - 1
powers = [pow(omega, i, p) for i in range(n)]
assert int(abs(cyclo.resultant(fmpz_poly(f)))) == p * ell**2
Fl = fmpz_mod_poly_ctx(ell)
root_factor = (Fl.gen() ** n + 1).gcd(Fl(f))
assert root_factor.degree() == 2
assert len(root_factor.factor()[1]) == 1
assert root_factor.gcd(root_factor(-Fl.gen())).degree() == 0
assert (ell, tuple(map(int, root_factor.coeffs()))) in panels
assert len(panels) == 16


def rotate(v, k):
    return tuple((v[j - k] if j >= k else -v[j + n - k]) for j in range(n))


orbit = {tuple(s * x for x in rotate(f, k)) for s in (-1, 1) for k in range(n)}
assert len(orbit) == 2 * n
counts, meeting, visits, anchorhits = {}, {}, 0, 0
for energy in range(1, 6):
    count = 0
    hits = 0
    for twos in range(energy // 4 + 1):
        ones = energy - 4 * twos
        k = ones + twos
        if not 1 <= k <= n:
            continue
        count_by_weight = 2**k * comb(n, k) * comb(k, twos)
        count += count_by_weight
        local = 0
        for rest in combinations(range(1, n), k - 1):
            sites = (0,) + rest
            for large in combinations(range(k), twos):
                weight = [(1 + int(i in large)) for i in range(k)]
                for signs in product((1, -1), repeat=k - 1):
                    visits += 1
                    values = tuple(s * w for s, w in zip((1,) + signs, weight))
                    if sum(c * powers[i] for i, c in zip(sites, values)) % p:
                        continue
                    word = [0] * n
                    for i, c in zip(sites, values):
                        word[i] = c
                    assert tuple(word) in orbit
                    local += 1
        assert (local * 2 * n) % k == 0
        hits += local * 2 * n // k
        anchorhits += local
    counts[energy] = count
    meeting[energy] = hits
assert list(meeting.values()) == [0, 0, 0, 0, 64]

M = ell**3
h = [[p] + [0] * (n - 1)]
for j in range(1, n):
    t = ((-powers[j]) * pow(M, -1, p)) % p
    t -= p if 2 * t > p else 0
    row = [M * t] + [0] * (n - 1)
    row[j] = 1
    h.append(row)
basis = [h[0]]
basis.extend(
    [[u + ell * j * v for u, v in zip(h[j], h[j + 1])] for j in range(1, n - 1)]
)
basis.append([u - ell**2 * v for u, v in zip(h[-1], h[0])])
tags = [0] + list(range(1, n - 1)) + [ell * p]
assert len({t % (ell**2) for t in tags}) == n
for j, b in enumerate(basis):
    scalar = p if j == 0 else 1
    pattern = [0] * n
    pattern[j] = scalar
    pattern[(j + 1) % n] += scalar * ell * tags[j] * (1 if j + 1 < n else -1)
    assert all((v - w) % M == 0 for v, w in zip(b, pattern))
    assert sum(v * w for v, w in zip(b, powers)) % p == 0
maxnorm = max(sum(x * x for x in row) for row in basis)
print(
    dict(
        n=n,
        p=p,
        omega=omega,
        foreign=ell,
        foreign_factor=str(root_factor),
        determinant_qualified_panels=len(panels),
        word=f,
        shells=counts,
        native_shells=meeting,
        anchors_enumerated=visits,
        anchors_native=anchorhits,
        basis_max_energy=maxnorm,
        exp_cap=next(k for k in range(100) if maxnorm < n**k),
    )
)
