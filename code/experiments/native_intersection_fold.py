"""Replay the complete degree-64 anchor search. Requires python-flint."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb

from flint import fmpq, fmpq_poly, fmpz, fmpz_mod_poly_ctx


def sigma(poly):
    return fmpq_poly([(-1)**i * value for i, value in enumerate(poly)])


def inverse(poly, modulus):
    gcd, coefficient, _ = poly.xgcd(modulus)
    assert gcd == 1
    return coefficient % modulus


def energy(poly):
    return sum(value * value for value in poly)


def signed_supports(dimension, size):
    signs = list(product((-1, 1), repeat=size))
    for sites in combinations(range(dimension), size):
        for values in signs:
            yield sites, values


def grade_four(dimension):
    for i in range(dimension):
        for value in (-2, 2):
            yield (i,), (value,)
    yield from signed_supports(dimension, 4)


def residue(sites, values, powers, prime):
    return sum(value * powers[i] for i, value in zip(sites, values)) % prime


def run():
    n, m, p, omega = 64, 32, 67073, 1266
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    x = fmpq_poly([0, 1])
    modulus = x**n + 1
    y = x**2
    powers = [pow(omega, i, p) for i in range(n)]
    even_powers = powers[::2]
    slots = defaultdict(list)
    inverses = {}
    for d in range(1, m // 2 + 1):
        slots[-omega * (1 - even_powers[d]) % p].append(d)
        inverses[d] = inverse(1 - y**d, modulus)
    assert len(slots) == 16

    tested = 0
    retained = Counter()
    anchors = []
    for sites, values in grade_four(m):
        tested += 1
        hit = residue(sites, values, even_powers, p)
        for d in slots.get(hit, ()):
            anchor = x * (1 - y**d)
            for i, value in zip(sites, values):
                anchor[2*i] = value
            assert energy(anchor) == 6 and int(anchor(omega)) % p == 0
            retained[d] += 1
            anchors.append((d, anchor))
    assert tested == 2*m + 16*comb(m, 4) == 575424
    assert sum(retained.values()) == 137 and retained[9] == 12

    # Compute every simple foreign-prime reading before examining any child word.
    prime_roots = defaultdict(list)
    for d, anchor in anchors:
        anchor_norm = int(anchor.resultant(modulus))
        odd_norm = anchor_norm // (anchor_norm & -anchor_norm)
        foreign_prime, remainder = divmod(odd_norm, p)
        assert remainder == 0
        if foreign_prime == p or not fmpz(foreign_prime).is_prime():
            continue
        field = fmpz_mod_poly_ctx(foreign_prime)
        t = field([0, 1])
        factor = field([int(a) for a in anchor]).gcd(t**n + 1)
        assert factor.degree() == 1
        beta = -int(factor[0]) % foreign_prime
        prime_roots[foreign_prime, beta].append(d)
    repetitions = {key: sorted(ds) for key, ds in prime_roots.items() if len(ds) > 1}
    assert sum(map(len, prime_roots.values())) == 43
    assert len({prime for prime, _ in prime_roots}) == 42
    assert repetitions == {(48779777, 27635174): [9, 10]}
    print(f"Prime residuals from 43 anchors. Repeated prime and root {repetitions}.")

    wins = []
    for d, anchor in anchors:
        candidate = anchor * inverses[d] % modulus
        if (candidate.denom() == 1 and 0 < energy(candidate) <= 4
                and int(candidate(omega)) % p == 0):
            wins.append((d, anchor, candidate))
    assert sorted(d for d, _, _ in wins) == [9, 10]
    d, anchor, winner = next(w for w in wins if w[0] == 9)
    assert all(f == winner for _, _, f in wins)
    assert winner == x - y**2 - y**12 - y**21
    assert anchor == x**60 - x**24 + x**22 - x**19 - x**4 + x
    print(f"Even words tested {tested}. Native anchors and divisions {sum(retained.values())}.")
    print(f"Winning exponents {sorted(d for d, _, _ in wins)}. Squared energy {energy(winner)}.")

    lower_counts = [
        sum(residue(sites, values, powers, p) == 0
            for sites, values in signed_supports(n, size))
        for size in range(1, 4)
    ]
    assert lower_counts == [0, 0, 0]
    print(f"Native counts at energies 1, 2 and 3: {lower_counts}.")

    c = anchor * inverse(sigma(anchor), modulus) % modulus
    assert c * sigma(c) % modulus == 1 and c * sigma(winner) % modulus == winner
    anchor_norm = int(anchor.resultant(modulus))
    foreign_prime, remainder = divmod(anchor_norm, 8 * p)
    assert remainder == 0 and foreign_prime == 48779777 and fmpz(foreign_prime).is_prime()
    assert c.denom() == p * foreign_prime and (p*c).denom() == foreign_prime
    assert energy(c) == fmpq(35827749491871, 3271805982721)
    (recorded_prime, beta), = repetitions
    assert recorded_prime == foreign_prime
    assert beta == 27635174 and beta != -beta % foreign_prime
    assert int(anchor(beta)) % foreign_prime == 0
    print(f"Denominator of T(p) {int((p*c).denom())}. Squared norm of c {energy(c)}.")
    print(f"Intersection index {foreign_prime}, extra root {beta}.")


if __name__ == "__main__":
    run()
