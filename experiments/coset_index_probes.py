"""Full-precision affine probe and transversal on a native Gaussian split.

Run with python3 experiments/coset_index_probes.py. Only the independent
small-modulus audit scans a residue square or the original physical box.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt


def center(x, modulus):
    return (x + modulus // 2) % modulus - modulus // 2


def gaussian_product(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def signed_norm(word):
    return sum(x * x for x in word)


def slope_list(modulus, index_bound):
    # The two independent charts are i+Z/M and i+Z/M. From distinct
    # probes in the real difference group we learn w * Im(s) = 0.
    probes = range(index_bound + 1)
    differences = {v - u for u, v in combinations(probes, 2)}
    transversal = range(index_bound)  # one generator: 1+digit <= H
    candidates = set()
    affine_branches = 0
    for w in sorted(differences):
        number_of_roots = gcd(w, modulus)
        for j in range(number_of_roots):
            b = j * (modulus // number_of_roots)
            for t in transversal:
                # Im((a+bi)(t+i)) = a+b*t.
                candidates.add(((1 - b * t) % modulus, b))
                affine_branches += 1
    return sorted(candidates), (len(probes), len(differences), affine_branches)


def read_physical(slope, modulus, prime, omega, cap):
    assert modulus > 2 * isqrt(cap)
    sr, si = slope
    radius = isqrt(cap)
    records = []
    tested = 0
    for br, bi in product(range(-radius, radius + 1), repeat=2):
        if br * br + bi * bi > cap:
            continue
        tested += 1
        ar, ai = gaussian_product((sr - omega, si), (br, bi))
        word = center(ar, modulus), br, center(ai, modulus), bi
        energy = signed_norm(word)
        if (
            0 < energy <= cap
            and sum(x * omega**j for j, x in enumerate(word)) % prime == 0
        ):
            records.append((energy, word))
    return sorted(records), tested


def check_native_scalar_lift(mu, word, slope, modulus, prime, omega):
    ar, br, ai, bi = word
    inverse_norm = pow(br * br + bi * bi, -1, modulus)
    inv_b = (br * inverse_norm, -bi * inverse_norm)
    energies = []
    for t in range(modulus):  # small independent proxy audit only
        if (slope[0] + slope[1] * t) % modulus != 1:
            continue
        alpha = tuple(center(x, modulus) for x in gaussian_product((t, 1), inv_b))
        a2 = gaussian_product(alpha, (ar, ai))
        b2 = gaussian_product(alpha, (br, bi))
        y = a2[0], b2[0], a2[1], b2[1]
        assert b2[0] % modulus == t and b2[1] % modulus == 1
        assert (a2[1] + omega * b2[1]) % modulus == 1
        assert sum(x * omega**j for j, x in enumerate(y)) % prime == 0
        assert signed_norm(y) == signed_norm(alpha) * mu
        energies.append(signed_norm(y))
    return energies


def run(precision, audit):
    prime, omega, index_bound = 41, 3, 3
    cap = omega * omega + 1  # original word X-omega
    modulus = 3**precision
    assert gcd(prime, modulus) == 1 and pow(omega, 4, prime) == prime - 1
    # Each numerator value x+i mod M lifts to a genuine u in the lower prime:
    # add M*k to x, with k=-(x+omega^2)/M mod p. Denominators are unrestricted.
    assert pow(modulus, -1, prime) * modulus % prime == 1
    candidates, acquisition_cost = slope_list(modulus, index_bound)
    outputs = {}
    work = 0
    for slope in candidates:
        records, n = read_physical(slope, modulus, prime, omega, cap)
        work += n
        if records:
            outputs[slope] = records
    print(
        f"t={precision} M={modulus} independent marginal sizes={modulus},{modulus} "
        f"probes/distinct differences/affine branches={acquisition_cost} "
        f"distinct directions={len(candidates)} physical tests={work}"
    )
    print(
        "  occupied directions and least physical records",
        [(s, len(rows), rows[0]) for s, rows in outputs.items()],
    )
    if not audit:
        return

    exact_pairs = Counter()
    for sr, si in product(range(modulus), repeat=2):
        exact_pairs[(sr, si)] = sum(
            (sr + si * t) % modulus == 1 for t in range(modulus)
        )
    assert set(candidates) == {
        s for s, count in exact_pairs.items() if count * index_bound >= modulus
    }
    assert sum(exact_pairs.values()) == modulus**2
    radius = isqrt(cap)
    ground = Counter()
    shell_directions = {}
    audit_tests = 0
    for word in product(range(-radius, radius + 1), repeat=4):
        audit_tests += 1
        energy = signed_norm(word)
        if (
            0 < energy <= cap
            and sum(x * omega**j for j, x in enumerate(word)) % prime == 0
        ):
            ground[energy] += 1
            ar, br, ai, bi = word
            directions = shell_directions.setdefault(energy, set())
            for sr, si in exact_pairs:
                apr, api = gaussian_product((sr - omega, si), (br, bi))
                if (ar - apr) % modulus == (ai - api) % modulus == 0:
                    directions.add((sr, si))
    mu = min(ground)
    good = [s for s, rows in outputs.items() if rows[0][0] == mu]
    source_mass = Fraction(len(good), len(candidates))
    raw_mass = Fraction(sum(exact_pairs[s] for s in shell_directions[mu]), modulus**2)
    print(
        "  independent audit",
        audit_tests,
        "physical boxes,",
        modulus**3,
        "scalar congruences, native histogram",
        dict(sorted(ground.items())),
    )
    print(
        "  distinct physical minima reached",
        len({w for s in good for e, w in outputs[s] if e == mu}),
        "uniform slope mass",
        source_mass,
        "independent pair slope mass",
        raw_mass,
    )
    for s in good:
        mu, word = outputs[s][0]
        proxy_energies = check_native_scalar_lift(mu, word, s, modulus, prime, omega)
        print(
            "  synchronized proxy count and physical energies",
            len(proxy_energies),
            proxy_energies,
        )
        assert len(proxy_energies) == exact_pairs[s]
    assert ground == {7: 8, 10: 8} and good == [(1, 6)]
    assert (source_mass, raw_mass) == (Fraction(1, 7), Fraction(4, 81))


if __name__ == "__main__":
    run(2, True)
    run(40, False)
