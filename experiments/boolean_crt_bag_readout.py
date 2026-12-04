"""Verify the singleton-bag examples in BOOLEAN_CRT_BAG_READOUT.md (python-flint)."""

from collections import Counter, defaultdict
from itertools import product
from math import comb, gcd, isqrt, prod
from random import Random

from flint import fmpz, fmpz_mat

SIGNS = (-1, 1)


def moment_vector(score, degree):
    return tuple(score**power for power in range(degree + 1))


def integral_basis(rows):
    nonzero = [row for row in rows if any(row)]
    if not nonzero:
        return []
    matrix = fmpz_mat(nonzero).hnf()
    return [tuple(map(int, row)) for row in matrix.tolist() if any(row)]


def shift_moments(row, offset):
    return tuple(
        sum(comb(power, j) * offset ** (power - j) * row[j] for j in range(power + 1))
        for power in range(len(row))
    )


def score_lattice(weights, allowed, degree, positive_count):
    states = {0: [moment_vector(0, degree)]}
    for weight, options in zip(weights, allowed):
        candidates = defaultdict(list)
        for used, basis in states.items():
            for sign in options:
                count = used + (sign == 1)
                if count <= positive_count:
                    candidates[count].extend(
                        shift_moments(row, sign * weight) for row in basis
                    )
        states = {count: integral_basis(rows) for count, rows in candidates.items()}
    return states.get(positive_count, [])


def signed_score(weights, signs):
    return sum(weight * sign for weight, sign in zip(weights, signs))


def direct_scores(weights, allowed, positive_count):
    return [
        signed_score(weights, signs)
        for signs in product(*allowed)
        if signs.count(1) == positive_count
    ]


def pin_and_prune(weights, target, positive_count, degree):
    allowed = [SIGNS for _ in weights]
    while all(allowed):
        survivors = []
        for site, options in enumerate(allowed):
            keep = []
            for sign in options:
                pinned = allowed.copy()
                pinned[site] = (sign,)
                basis = score_lattice(weights, pinned, degree, positive_count)
                scores = direct_scores(weights, pinned, positive_count)
                assert basis == integral_basis(
                    moment_vector(value, degree) for value in scores
                )
                if integral_basis([*basis, moment_vector(target, degree)]) == basis:
                    keep.append(sign)
            survivors.append(tuple(keep))
        if survivors == allowed:
            break
        allowed = survivors
    return direct_scores(weights, allowed, positive_count)


def native_shell_counts(n, prime, root, budget):
    residues = [pow(root, site, prime) for site in range(n)]
    counts = Counter()
    tested = 0

    def visit(site, energy, residue):
        nonlocal tested
        if site == n:
            tested += 1
            if residue % prime == 0:
                counts[energy] += 1
            return
        limit = isqrt(budget - energy)
        for digit in range(-limit, limit + 1):
            visit(site + 1, energy + digit * digit, residue + digit * residues[site])

    visit(0, 0, 0)
    return tested, counts


def native_replay():
    n, prime, root = 8, 881, 767
    tested, counts = native_shell_counts(n, prime, root, 7)
    assert tested == 12369 and counts == {0: 1, 7: 16}
    sites = (0, 1, 2, 3, 4, 6, 7)
    weights = [
        (pow(root, site, prime) + prime // 2) % prime - prime // 2 for site in sites
    ]
    assert weights == [1, -114, -219, 298, 387, -177, -85]
    sample = (1, -1, 1, -1, -1, 1, -1)
    native = {
        (signs, signed_score(weights, signs))
        for signs in product(SIGNS, repeat=len(sites))
        if signed_score(weights, signs) % prime == 0
    }
    assert native == {(sample, -prime), (tuple(-sign for sign in sample), prime)}

    # Global sign reversal gives the positive-carry arms from the negative-carry data.
    expected_by_degree = {
        1: {2: 21, 3: 35, 4: 35, 5: 21},
        2: {2: 15, 3: 35, 4: 35, 5: 21},
        3: {3: 35, 4: 35},
    }
    carry_bound = sum(map(abs, weights)) // prime
    print(
        f"native n={n}, p={prime}, root={root}: {tested} words, 16 at energy 7; "
        "two signings on the supplied support"
    )
    for degree, negative in expected_by_degree.items():
        expected = {(-1, h): count for h, count in negative.items()}
        expected.update({(1, len(sites) - h): count for h, count in negative.items()})
        observed = {}
        for carry in range(-carry_bound, carry_bound + 1):
            for h in range(len(sites) + 1):
                remaining = pin_and_prune(weights, carry * prime, h, degree)
                if remaining:
                    assert len(set(remaining)) == len(remaining)
                    observed[carry, h] = len(remaining)
                for signs, score in native:
                    if score == carry * prime and signs.count(1) == h:
                        assert score in remaining
        assert observed == expected
        print(
            f"degree {degree}: {len(observed)} surviving (carry, positive-count) arms, "
            f"native arms retain {observed[-1, sample.count(1)]} signings each"
        )


def affine_lattice_contains(weights, positive_count, target):
    """Exact degree-one membership for a signed score with a fixed Hamming count."""
    if not 0 <= positive_count <= len(weights):
        return False
    one_score = 2 * sum(weights[:positive_count]) - sum(weights)
    step = 0
    if 0 < positive_count < len(weights):
        for weight in weights[1:]:
            step = gcd(step, 2 * (weight - weights[0]))
    if step == 0:
        return target == one_score
    return (target - one_score) % step == 0


def synthetic_replay():
    size = 64
    primes = []
    candidate = 8 * size + 1
    while len(primes) < size:
        if fmpz(candidate).is_prime():
            primes.append(candidate)
        candidate += 2
    modulus = prod(primes)
    weights = []
    for prime in primes:
        quotient = modulus // prime
        multiplier = 2 if (1 + quotient) % prime == 0 else 1
        weights.append(1 + multiplier * quotient)
    assert modulus.bit_length() == 608 and 2 * sum(weights) < modulus
    assert all(gcd(weight, modulus) == 1 for weight in weights)

    rng = Random(331)
    expected_signs = tuple(rng.choice(SIGNS) for _ in weights)
    target = signed_score(weights, expected_signs)
    successful = {}
    for count in range(size + 1):
        allowed = []
        for site, weight in enumerate(weights):
            free = weights[:site] + weights[site + 1 :]
            options = tuple(
                sign
                for sign in SIGNS
                if affine_lattice_contains(
                    free, count - (sign == 1), target - sign * weight
                )
            )
            allowed.append(options)
        if all(allowed):
            successful[count] = allowed
    assert expected_signs.count(1) == 27
    assert successful == {27: [(sign,) for sign in expected_signs]}
    print(
        "synthetic 64 signs, 608-bit prime product: 65 counts tested, "
        "one survives (27 positive), all 64 signs recovered"
    )


if __name__ == "__main__":
    native_replay()
    synthetic_replay()
