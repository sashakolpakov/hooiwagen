"""Price a complete affine family of dyadic square tags without listing tags.

Run: python3 experiments/affine_square_windows.py
Requires python-flint for the input-only LLL source. Binary family pricing
itself uses only integer arithmetic. The optional independent native join
runs after acquisition and supplies the minimum certificate.

For H=h0+4V+8R mod16, h0 mod4 determines root parity d uniquely. Writing
f=d+2u gives T_d(u)=u^2+du in b+V, b=(h0-d^2)/4 mod2. At energy
weight(d), every word is ternary: even sites force u_i=0; odd sites give
the signs. Solve this affine binary system, pin global negation, enumerate
only its computed residual dimension, and verify the original prime.
If d has odd coefficient sum, it is a unit modulo2, and ker(T_d)={0,d};
the post-pin dimension is therefore at most dim(V), independently of n.

The illustrative input was selected in a disclosed 154-case exploration.
Its sources are nonminimum words, but a raw pair control also finds the
minimum. This proves neither a new uniform acquisition bound nor a gain
beyond that control. No minimum, sign pattern or square tag seeds search.
"""

import json
from itertools import combinations, product
from time import perf_counter

from flint import fmpz_mat

if __package__:
    from .dyadic_square_readout import divpi, divpow, minus, mul, plus
    from .native_target_selection import select_orbit
else:
    from dyadic_square_readout import divpi, divpow, minus, mul, plus
    from native_target_selection import select_orbit


def energy(word):
    return sum(a * a for a in word)


def evaluate(word, root, modulus):
    return sum(a * pow(root, i, modulus) for i, a in enumerate(word)) % modulus


def bits(word):
    return sum((a % 2) << i for i, a in enumerate(word))


def multiply_mod_two(a, b, n):
    out, mask = 0, (1 << n) - 1
    for j in range(n):
        if b >> j & 1:
            out ^= ((a << j) | (a >> (n - j))) & mask if j else a
    return out


def linearized_square(u, d, n):
    return multiply_mod_two(u, u, n) ^ multiply_mod_two(u, d, n)


def independent(vectors):
    basis = {}
    for value in vectors:
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return list(basis.values())


def contains(basis, value):
    for row in sorted(basis, reverse=True):
        if value >> (row.bit_length() - 1) & 1:
            value ^= row
    return not value


def affine_solve(columns, target):
    """Particular coefficient vector and a basis of all column relations."""
    basis, kernel = {}, []
    for j, value in enumerate(columns):
        coefficient = 1 << j
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = value, coefficient
                break
            row, witness = basis[pivot]
            value ^= row
            coefficient ^= witness
        if not value:
            kernel.append(coefficient)
    coefficient = 0
    while target:
        pivot = target.bit_length() - 1
        if pivot not in basis:
            return None
        row, witness = basis[pivot]
        target ^= row
        coefficient ^= witness
    return coefficient, kernel


def parity_from_square_mod_four(h):
    """Invert the injective square map R/2R -> R/4R, or reject."""
    n = len(h)
    reduced = [x % 4 for x in h]
    unit, valuation = reduced, 0
    while valuation < 2 * n:
        quotient = divpi(unit)
        if quotient is None:
            break
        unit, valuation = quotient, valuation + 1
    if valuation == 2 * n:
        return 0
    if valuation % 2:
        return None
    t = valuation // 2
    pi = [1] + [0] * (n - 1)
    if n == 1:
        pi[0] += 1
    else:
        pi[1] -= 1
    powers = [[1] + [0] * (n - 1)]
    for _ in range(n):
        powers.append(mul(powers[-1], pi))
    u = [0] * n
    for j in range(n - t):
        quotient = divpow(minus(unit, mul(u, u)), 2 * j)
        if quotient is None:
            return None
        if sum(quotient) % 2:
            u = plus(u, powers[j])
        if divpow(minus(unit, mul(u, u)), 2 * j + 2) is None:
            return None
    parity = bits(mul(powers[t], u))
    d = [parity >> i & 1 for i in range(n)]
    assert all((a - b) % 4 == 0 for a, b in zip(mul(d, d), h))
    return parity


def price_family(base, profile_vectors, prime, root):
    """All native roots of H at minimal nonzero parity energy, up to +/-.

    Each profile vector is a bit mask in coefficient coordinates. This
    costs polynomial setup plus 2^e word checks for the COMPUTED residual
    dimension e. No individual mod16 tag is passed to the readout.
    """
    n = len(base)
    parity = parity_from_square_mod_four(base)
    if not parity:
        return {
            "status": "no nonzero minimal-parity root",
            "candidates": 0,
            "words": [],
        }
    sites = [i for i in range(n) if parity >> i & 1]
    d = [parity >> i & 1 for i in range(n)]
    basis = independent(profile_vectors)
    target = bits([(a - b) // 4 for a, b in zip(base, mul(d, d))])
    columns = [linearized_square(1 << i, parity, n) for i in sites] + basis
    solution = affine_solve(columns, target)
    if solution is None:
        return {"status": "empty affine system", "candidates": 0, "words": []}
    particular, kernel = solution

    def project(coefficient):
        return sum(((coefficient >> j) & 1) << i for j, i in enumerate(sites))

    u = project(particular)
    free = independent(project(v) for v in kernel)
    # Global negation adds d to u, so this pin loses no SVP solution.
    pivot = next(v for v in free if v >> sites[0] & 1)
    free.remove(pivot)
    if u >> sites[0] & 1:
        u ^= pivot
    free = [v ^ pivot if v >> sites[0] & 1 else v for v in free]
    words = []
    for mask in range(1 << len(free)):
        value = u
        for j, vector in enumerate(free):
            if mask >> j & 1:
                value ^= vector
        word = [(1 if not (value >> i & 1) else -1) if d[i] else 0 for i in range(n)]
        square = mul(word, word)
        assert all((a - b) % 4 == 0 for a, b in zip(square, base))
        third_digit = bits([(a - b) // 4 for a, b in zip(square, base)])
        assert contains(basis, third_digit)
        assert energy(word) == len(sites)
        if not evaluate(word, root, prime):
            words.append(word)
    return {
        "status": "priced",
        "parity_weight": len(sites),
        "profile_rank": len(basis),
        "raw_tag_exponent": n + len(basis),
        "root_dimension_after_pin": len(free),
        "candidates": 1 << len(free),
        "words": words,
    }


def small_checks():
    # Complete all-target parity inversion on R/4R in degree two.
    expected = {}
    for d in product(range(2), repeat=2):
        expected[tuple(x % 4 for x in mul(d, d))] = bits(d)
    for h in product(range(4), repeat=2):
        assert parity_from_square_mod_four(h) == expected.get(h)
    # Joint family against all physical sign words, not against given tags.
    n, prime, root = 8, 17, 3
    validation_word = [1, 0, 0, 0, 0, 1, 0, 1]
    bases = (
        [1] + [0] * (n - 1),
        mul(validation_word, validation_word),
        [1, 1] + [0] * (n - 2),
    )
    for base in bases:
        for vectors in ([], [1], [1, 2], [3, 5, 9]):
            answer = price_family(base, vectors, prime, root)
            parity = parity_from_square_mod_four(base)
            brute = []
            if parity:
                sites = [i for i in range(n) if parity >> i & 1]
                for signs in product((-1, 1), repeat=len(sites)):
                    if signs[0] != 1:
                        continue
                    word = [0] * n
                    for i, sign in zip(sites, signs):
                        word[i] = sign
                    square = mul(word, word)
                    if any((a - b) % 4 for a, b in zip(square, base)):
                        continue
                    third = bits([(a - b) // 4 for a, b in zip(square, base)])
                    if contains(independent(vectors), third) and not evaluate(
                        word, root, prime
                    ):
                        brute.append(word)
            assert sorted(answer["words"]) == sorted(brute)
    return {"parity_targets": 16, "joint_families": 12}


def input_rows(n, prime, root):
    inverse = pow(pow(root, n - 1, prime), -1, prime)
    rows = [
        [int(i == j) for j in range(n - 1)] + [-pow(root, i, prime) * inverse % prime]
        for i in range(n - 1)
    ] + [[0] * (n - 1) + [prime]]
    original = fmpz_mat(rows)
    reduced, change = original.lll(delta=0.99, eta=0.51, gram="exact", transform=True)
    assert abs(change.det()) == 1 and change * original == reduced
    return [[int(a) for a in row] for row in reduced.tolist()]


def native_demo():
    n, prime, root = 16, 47809, 21588
    rows = input_rows(n, prime, root)
    baseline = min(map(energy, rows))
    ordered = sorted(enumerate(rows), key=lambda x: (energy(x[1]), x[0]))
    sources = [(["row", j], row) for j, row in ordered]
    for (i, a), (j, b) in combinations(ordered, 2):
        for sign in (-1, 1):
            sources.append((["pair", i, j, sign], [x + sign * y for x, y in zip(a, b)]))
    pair_control = min(energy(g) for _, g in sources if any(g))
    rounded_control = baseline
    for _, g in sources:
        rounded = [(1 if x > 0 else -1) if x % 2 else 0 for x in g]
        if any(rounded) and not evaluate(rounded, root, prime):
            rounded_control = min(rounded_control, energy(rounded))
    unique, seen = [], set()
    for origin, g in sorted(sources, key=lambda x: energy(x[1])):
        key = tuple(x % 4 for x in g)
        if key not in seen and energy(g) >= baseline:
            seen.add(key)
            unique.append((origin, g))
    families = candidates = 0
    certificate = None
    for count in (2, 4, 8, 16):
        anchors = ordered[:count]
        for origin, g in unique:
            parity = bits(g)
            if not 0 < parity.bit_count() < baseline:
                continue
            vectors = [linearized_square(bits(a), parity, n) for _, a in anchors]
            answer = price_family(mul(g, g), vectors, prime, root)
            families += 1
            candidates += answer["candidates"]
            if answer["words"]:
                certificate = {
                    "source": origin,
                    "source_energy": energy(g),
                    "anchor_rows": [j for j, _ in anchors],
                    "anchor_energies": [energy(a) for _, a in anchors],
                    "family": answer,
                }
                break
        if certificate:
            break
    assert certificate is not None
    optimum = min(map(energy, certificate["family"]["words"]))
    # Independent exact minimum verification happens only after acquisition.
    reference = select_orbit(n, prime, root)
    assert optimum == reference.optimum == 8 < baseline == 9
    assert certificate["source_energy"] > optimum
    assert min(certificate["anchor_energies"]) > optimum
    return {
        "input": [n, prime, root],
        "plain_lll": baseline,
        "pair_control": pair_control,
        "rounded_control": rounded_control,
        "families_priced": families,
        "physical_candidates": candidates,
        "certificate": certificate,
        "independent_minimum": reference.optimum,
        "reference_builds": reference.build_count,
        "reference_queries": reference.query_count,
        "gain_beyond_controls": optimum < min(pair_control, rounded_control),
    }


if __name__ == "__main__":
    start = perf_counter()
    print(
        json.dumps(
            {
                "small_checks": small_checks(),
                "native": native_demo(),
                "seconds": perf_counter() - start,
            },
            indent=2,
        )
    )
