"""Enumerate small lower-field cofactor ideals and test their CM phases.

The base input is the split native prime P=(1889,Y-31) in degree 16.
The second input is its scalar extension under Y=X^2 to degree 32, a
single prime of residue degree two. Both use the coefficient metric.

The negative control enumerates the full degree-eight Minkowski catalogue
and applies the stronger degree-eight Hermite cap. In the positive example
the degree-sixteen catalogue stops at 4*32=128. This is a search budget,
not that field's universal cap. The extension was deliberately chosen
from the previously studied base example. Its orthogonal block split also
solves the extended SVP directly. No minimum, foreign prime or root of a
foreign prime is passed to the catalogue constructor.

Requires python-flint. Run 'python3 experiments/cm_decomposition_core.py'.
"""

import json
from dataclasses import dataclass
from itertools import combinations, product
from math import gcd

from flint import arb, ctx, fmpq_poly, fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

from cm_reflection_targets import conjugate, dot, price_fixed_space, rotations


BASE_DEGREE = 16
PRIME = 1889
OMEGA = 31
X = fmpz_poly([0, 1])


@dataclass(frozen=True)
class Place:
    prime: int
    factor: tuple
    norm: int


def multiplicative_order(a, modulus):
    if gcd(a, modulus) != 1:
        raise ValueError("the residue must be a unit")
    power = a % modulus
    order = 1
    while power != 1:
        power = power * a % modulus
        order += 1
    return order


def minkowski_cap(m):
    ctx.prec = 128
    bound = (2 / arb.pi()) ** (m // 2) * m ** (m // 2)
    result = bound.floor().unique_fmpz()
    if result is None:
        raise ArithmeticError("insufficient precision for the integral cap")
    return int(result)


def catalogue(m, bound):
    """Every integral ideal, by unique prime factorization, including the unit ideal."""
    places = [Place(2, (1, 1), 2)] if bound >= 2 else []
    for ell in range(3, bound + 1, 2):
        if not fmpz(ell).is_prime():
            continue
        degree = multiplicative_order(ell, 2 * m)
        norm = ell ** degree
        if norm > bound:
            continue
        field = fmpz_mod_poly_ctx(ell)
        factors = (field.gen() ** m + 1).factor()[1]
        assert len(factors) * degree == m
        for poly, exponent in factors:
            assert exponent == 1 and poly.degree() == degree
            places.append(Place(ell, tuple(map(int, poly.coeffs())), norm))
    places.sort(key=lambda p: (p.norm, p.prime, p.factor))

    def extend(start, factors, norm):
        yield factors, norm
        for j in range(start, len(places)):
            place = places[j]
            if norm * place.norm > bound:
                break
            yield from extend(j, factors + (place,), norm * place.norm)

    return list(extend(0, (), 1))


def coeffs(poly, n):
    return tuple(int(poly[i]) for i in range(n))


def evaluate(poly, root, p):
    return sum(int(x) * pow(root, j, p) for j, x in enumerate(poly.coeffs())) % p


def absolute_norm(poly, m):
    return abs(int((X ** m + 1).resultant(poly)))


def split_generator(m, p, root, require_even):
    """Look for a principal generator using only exact-LLL rows and the dyadic prime."""
    rows = [[p] + [0] * (m - 1)]
    for j in range(1, m):
        row = [0] * m
        row[0], row[j] = -pow(root, j, p), 1
        rows.append(row)
    basis = fmpz_mat(rows).lll(delta=0.99, gram="exact")
    modulus = fmpq_poly(X ** m + 1)
    _, inverse, _ = fmpq_poly([1, -1]).xgcd(modulus)
    for row in basis.tolist():
        energy = int(dot(row, row))
        if require_even and energy % 2:
            continue
        word = fmpz_poly(row)
        norm = absolute_norm(word, m)
        if norm % p:
            raise ArithmeticError("row outside its split prime")
        quotient = norm // p
        if quotient & (quotient - 1):
            continue
        generator = fmpq_poly(word) * inverse ** (quotient.bit_length() - 1) % modulus
        assert generator.denom() == 1
        result = generator.numer()
        assert evaluate(result, root, p) == 0 and absolute_norm(result, m) == p
        return result, energy
    raise ArithmeticError("the available LLL rows did not certify a generator")


def generator_of_place(place, m):
    if place.prime == 2:
        return 1 - X
    if len(place.factor) != 2:
        raise ArithmeticError("this replay has no generator routine for this residue degree")
    root = -place.factor[0] % place.prime
    result, _ = split_generator(m, place.prime, root, require_even=False)
    return result


def phase_key(word):
    """Phase modulo all roots of unity in this physical field."""
    n = len(word)
    modulus = fmpq_poly(X ** n + 1)
    gcd_poly, inverse, _ = fmpq_poly(list(conjugate(word))).xgcd(modulus)
    assert gcd_poly == 1
    phase = fmpq_poly(list(word)) * inverse % modulus
    denominator = int(phase.denom())
    return denominator, min(rotations(coeffs(phase.numer(), n)))


def embed(word, degree, shift=0):
    step = degree // len(word)
    assert step * len(word) == degree and 0 <= shift < step
    result = [0] * degree
    for j, x in enumerate(word):
        result[step * j + shift] = x
    return tuple(result)


def phase_catalogue(ideal_list, m, base_generator):
    """Changing the generator by a unit changes the phase only by CM torsion."""
    base_modulus = X ** BASE_DEGREE + 1
    lower_modulus = X ** m + 1
    generators = {}
    phases = {}
    for ideal, _ in ideal_list:
        core_generator = fmpz_poly([1])
        for place in ideal:
            if place not in generators:
                generators[place] = generator_of_place(place, m)
            core_generator = core_generator * generators[place] % lower_modulus
        lifted = fmpz_poly(list(embed(coeffs(core_generator, m), BASE_DEGREE)))
        word = coeffs(base_generator * lifted % base_modulus, BASE_DEGREE)
        phases.setdefault(phase_key(word), word)
    return phases


def price(phases, cap):
    # Both input lattices are sums of independent copies of the base lattice.
    # A minimum occupies exactly one copy, and any phase shift between copies
    # is a root of unity. Both root-power parities cover every fixed-space price.
    powers = [pow(OMEGA, j, PRIME) for j in range(BASE_DEGREE)]
    best = None
    work = [0, 0, 0]
    for center in phases.values():
        for parity in range(2):
            candidate, counts = price_fixed_space(center, parity, PRIME, powers, cap)
            work = [a + b for a, b in zip(work, counts)]
            if candidate is not None and (best is None or candidate < best):
                best = candidate
    return best, work


def base_first_shell(cap):
    """Independent exact enumeration of every rotation orbit through the first hit."""
    powers = [pow(OMEGA, j, PRIME) for j in range(BASE_DEGREE)]
    tested = 0
    for energy in range(1, cap + 1):
        if energy > 6:
            raise ValueError("this compact reference covers energies through six")
        hits = set()
        for doubles in range(energy // 4 + 1):
            singles = energy - 4 * doubles
            if singles == 0:
                # The only such positive energy through six is one +/-2 digit.
                assert doubles == 1 and PRIME > 2
                continue
            for double_sites in combinations(range(1, BASE_DEGREE), doubles):
                available = [j for j in range(1, BASE_DEGREE) if j not in double_sites]
                for single_sites in combinations(available, singles - 1):
                    for signs in product((-1, 1), repeat=doubles + singles - 1):
                        word = [0] * BASE_DEGREE
                        word[0] = 1
                        for j, s in zip(double_sites, signs):
                            word[j] = 2 * s
                        for j, s in zip(single_sites, signs[doubles:]):
                            word[j] = s
                        tested += 1
                        if dot(word, powers) % PRIME == 0:
                            hits.add(min(rotations(tuple(word))))
        if hits:
            return energy, sorted(hits), tested
    raise ArithmeticError("reference found no bounded word")


def verify_core(orbit, n, m):
    """Independent postselection factor and local degree computation."""
    base = fmpz_poly(list(orbit))
    physical = fmpz_poly(list(embed(orbit, n)))
    norm = absolute_norm(base, BASE_DEGREE)
    assert absolute_norm(physical, n) == norm ** (n // BASE_DEGREE)
    assert norm % PRIME == 0 and norm % PRIME ** 2 != 0
    factors = [(int(p), int(e)) for p, e in fmpz(norm // PRIME).factor()]
    data = []
    for ell, exponent in factors:
        if ell == 2:
            data.append({"prime": ell, "base_valuation": exponent, "ramified": True})
            continue
        residue_degree = multiplicative_order(ell, 2 * n)
        field_degree = n // residue_degree
        frobenius = {pow(ell, j, 2 * n) for j in range(residue_degree)}
        fixes_lower = {j for j in range(1, 2 * n, 2) if j % (2 * m) == 1}
        field = fmpz_mod_poly_ctx(ell)
        z = field.gen()
        base_factor = field(base.coeffs()).gcd(z ** BASE_DEGREE + 1)
        # The replay's postselection cofactors each have valuation one and
        # degree one in the original base. A change of physical degree changes
        # the residue degree of that very same oriented place.
        assert exponent == 1 and base_factor.degree() == 1
        root = -int(base_factor[0]) % ell
        physical_factor = field(physical.coeffs()).gcd(z ** n + 1)
        assert physical_factor == z ** (n // BASE_DEGREE) - root
        assert physical_factor.is_irreducible() and physical_factor.degree() == residue_degree
        data.append({"prime": ell, "base_valuation": exponent,
                     "base_root": root, "physical_factor_coefficients": list(map(int, physical_factor.coeffs())),
                     "full_residue_degree": residue_degree,
                     "decomposition_field_degree": field_degree,
                     "frobenius_subgroup": sorted(frobenius),
                     "decomposition_field_in_selected_field": fixes_lower <= frobenius})
    return data


def replay():
    assert fmpz(PRIME).is_prime() and multiplicative_order(OMEGA, PRIME) == 2 * BASE_DEGREE
    assert pow(OMEGA, (PRIME - 1) // 2, PRIME) == PRIME - 1
    # Each test's finite prime catalogue is constructed without any native word.
    # The exact E=degree-eight Hermite bound is gamma_8^(8/2)=2^4=16.
    specifications = [(16, 8, minkowski_cap(8), 16), (32, 16, 4 * 32, 4 * 32)]
    catalogues = []
    for n, m, search_cap, retained_cap in specifications:
        ideals = catalogue(m, search_cap)
        retained = [(c, norm) for c, norm in ideals if norm <= retained_cap]
        assert sum(not c for c, _ in retained) == 1
        catalogues.append((n, m, search_cap, retained_cap, ideals, retained))

    # Use even-energy rows only, so the odd first shell supplies no guide.
    base_generator, cap = split_generator(BASE_DEGREE, PRIME, OMEGA, require_even=True)
    assert cap <= 6 and absolute_norm(base_generator, BASE_DEGREE) == PRIME
    assert cap ** (BASE_DEGREE // 2) < PRIME ** 2
    output = []
    for n, m, search_cap, retained_cap, ideals, retained in catalogues:
        phases = phase_catalogue(retained, m, base_generator)
        best, work = price(phases, cap)
        output.append((phases, {
            "degree": n, "core_field_degree": m, "native_prime_residue_degree": n // BASE_DEGREE,
            "native_prime_norm": PRIME ** (n // BASE_DEGREE),
            "minkowski_cap": minkowski_cap(m), "catalogue_search_cap": search_cap,
            "retained_cap": retained_cap, "enumerated_ideals_including_unit": len(ideals),
            "retained_ideals_including_unit": len(retained),
            "retained_odd_rational_primes": sorted({v.prime for c, _ in retained for v in c if v.prime != 2}),
            "phase_classes": len(phases), "phases_including_all_torsion": 2 * n * len(phases),
            "fixed_prices": 2 * len(phases), "pricing_work_left_right_matches": work,
            "best_verified_energy": best[0] if best else None,
            "base_word_from_price": best[1] if best else None,
        }))

    # Only now consult the independent first shell.
    energy, orbits, checked = base_first_shell(cap)
    for (phases, report), (n, m, _, _, _, _) in zip(output, catalogues):
        physical_keys = {phase_key(embed(center, n)) for center in phases.values()}
        matches = []
        for representative in orbits:
            assert all(
                (phase_key(embed(representative, n, shift)) in physical_keys)
                == (phase_key(representative) in phases)
                for shift in range(n // BASE_DEGREE)
            )
            matches.append(phase_key(representative) in phases)
        report.update(independent_minimum=energy, complete_shell_root_orbits=len(orbits),
                      covered_shell_orbits=sum(matches), independent_base_trials=checked,
                      postselection_cofactors=[verify_core(f, n, m) for f in orbits])
        assert len(physical_keys) == len(phases)
    assert energy == 5 and len(orbits) == 2
    assert output[0][1]["covered_shell_orbits"] == 0
    assert output[1][1]["covered_shell_orbits"] == 2 and output[1][1]["best_verified_energy"] == 5
    return {"native_base": [BASE_DEGREE, PRIME, OMEGA], "energy_cap_from_even_row": cap,
            "zero_foreign_prime_case": "the unit ideal is included",
            "runs": [r for _, r in output]}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
