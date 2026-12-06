"""Search CM phases on a fully split native prime using a lower-field ideal catalogue.

Run with python-flint: python experiments/native_cm_core_search.py
The input is the degree, prime and root. The search budget for lower ideals is 4*n.
The default fixture was selected offline by combining two five-term words in a
degree-16 prime over 97, factoring their interleaved norms, and checking candidate
native primes for a strict improvement over the unit-core phases. None of the
source words, the prime 97, an orientation, or an energy threshold enters selection.
"""

import json
from collections import defaultdict
from itertools import islice

from flint import fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

from cm_decomposition_core import absolute_norm, catalogue, coeffs, embed, generator_of_place, phase_key
from cm_reflection_targets import conjugate, fixed_equation, rotations
from exact_svp import enumerate_minimum
from folded_anchor_windows import native_basis
from half_degree_carrier_cut import check_input, norm, price_basis, syndrome
from multiplicative_tower_cut import impose_evaluation


DEFAULT = (32, 19_536_883_841, 3_683_506_092)
X = fmpz_poly([0, 1])


def native_phase_seed(n, p, omega):
    """Certify one h with (h)=P/bar(P) and h bar(h)=1. An LLL miss is inconclusive."""
    modulus = X**n + 1
    basis = native_basis(n, p, omega)
    check = fmpz_poly([pow(omega, j, p) for j in range(n)])
    # In the orthonormal coefficient basis, P* = bar(P)^-1 = R + Z*check/p.
    # Multiplying by P gives p*(P/bar(P)) = p*P + check*P.
    rows = [[p * a for a in row] for row in basis]
    rows += [coeffs(fmpz_poly(row) * check % modulus, n) for row in basis]
    hnf = fmpz_mat(rows).hnf()
    numerator = fmpz_mat([list(row) for row in hnf.tolist() if any(row)])
    assert abs(numerator.det()) == p**n
    reduced, transform = numerator.lll(delta=0.99, gram="exact", transform=True)
    assert transform * numerator == reduced and abs(transform.det()) == 1
    for row in reduced.tolist():
        digits = tuple(map(int, row))
        if norm(digits) != p * p:
            continue
        element = fmpz_poly(list(digits))
        if element * fmpz_poly(list(conjugate(digits))) % modulus != p * p:
            continue
        # Inclusion (h) subset P/bar(P) is certified above. Both have ideal
        # norm one, hence are equal. Hilbert 90 supplies a center with phase h.
        center = element + p if element != -p else X ** (n // 2)
        assert (p * center - element * fmpz_poly(list(conjugate(coeffs(center, n))))) % modulus == 0
        return center
    raise ArithmeticError("LLL did not supply a certified norm-one generator")


def catalogue_guides(n, p, omega):
    """Return all distinct phase classes for this catalogue, modulo all root twists."""
    m = n // 2
    modulus = X**n + 1
    lower_modulus = X**m + 1
    lower_ideals = catalogue(m, 4 * n)
    center = native_phase_seed(n, p, omega)
    generators = {}
    by_phase = {}
    for ideal, ideal_norm in lower_ideals:
        gamma = fmpz_poly([1])
        for place in ideal:
            if place not in generators:
                generators[place] = generator_of_place(place, m)
            gamma = gamma * generators[place] % lower_modulus
        # Multiplication by gamma changes the phase by gamma/bar(gamma).
        # Any change of principal generator by a unit changes it by CM torsion.
        lift = fmpz_poly(list(embed(coeffs(gamma, m), n)))
        guide = coeffs(center * lift % modulus, n)
        key = phase_key(guide)
        origins = tuple((place.prime, place.factor) for place in ideal)
        if key not in by_phase:
            by_phase[key] = (guide, [])
        by_phase[key][1].append((ideal_norm, origins))
    return len(lower_ideals), by_phase


def price_reflection(n, p, omega, guide, twist, node_cap):
    """Saturate the reflection equations, impose the native check, and price rank n/2."""
    units = islice(rotations((1,) + (0,) * (n - 1)), n)
    equations = fmpz_mat([fixed_equation(unit, guide, twist) for unit in units])
    hnf, transform = equations.hnf(transform=True)
    assert transform * equations == hnf and abs(transform.det()) == 1
    rank = hnf.rank()
    assert rank == n // 2 and all(not any(r) for r in hnf.tolist()[rank:])
    fixed_lattice = fmpz_mat(transform.tolist()[rank:])
    basis = impose_evaluation(fixed_lattice, omega, p)
    result = price_basis(basis, node_cap)
    if result["status"] != "exact":
        raise ArithmeticError("inconclusive: a reflection price reached its node cap")
    word = result["witness"]
    assert syndrome(word, omega, p) == 0 and norm(word) == result["price"]
    assert not any(fixed_equation(word, guide, twist))
    return result


def select(n, p, omega, node_cap=100_000):
    check_input(n, p, omega)
    ideal_count, guides = catalogue_guides(n, p, omega)
    scores = defaultdict(list)
    best = None
    nodes = 0
    for guide, origins in guides.values():
        # Signed rotation f -> X*f changes the root twist by X^2 and
        # transports P isometrically. Exactly two twist representatives suffice.
        cheapest_ideal_norm = min(weight for weight, _ in origins)
        for twist in (0, 1):
            result = price_reflection(n, p, omega, guide, twist, node_cap)
            nodes += result["nodes"]
            scores[cheapest_ideal_norm].append(result["price"])
            candidate = result["price"], result["witness"]
            if best is None or candidate < best:
                best = candidate
    return dict(input=[n, p, omega], catalogue_cap=4*n, ideals_including_unit=ideal_count,
                phase_classes=len(guides), physical_phases=2*n*len(guides), exact_prices=2*len(guides),
                price_nodes=nodes, best_by_least_core_norm={k: min(v) for k, v in scores.items()},
                price=best[0], witness=best[1]), guides


def independent_shell(n, p, omega):
    """Enumerate full-space minimizers without using any phase or a candidate word."""
    basis = fmpz_mat(native_basis(n, p, omega))
    reduced, transform = basis.lll(transform=True)
    assert transform * basis == reduced and abs(transform.det()) == 1
    rows = [list(map(int, row)) for row in reduced.tolist()]
    upper = min(map(norm, rows))
    gram = [list(map(int, row)) for row in (reduced * reduced.transpose()).tolist()]
    energy, coefficients, nodes = enumerate_minimum(gram, upper, 1_000_000)
    reps = set()
    for coeff in coefficients:
        word = tuple(sum(a*b for a, b in zip(coeff, column)) for column in zip(*rows))
        assert norm(word) == energy and syndrome(word, omega, p) == 0
        reps.add(min(rotations(word)))
    assert len(coefficients) == 2*n*len(reps)
    return energy, sorted(reps), nodes, upper


def replay(n, p, omega):
    result, guides = select(n, p, omega)
    energy, orbits, nodes, upper = independent_shell(n, p, omega)
    assert result["price"] >= energy
    audit = []
    for word in orbits:
        key = phase_key(word)
        matching = guides[key][1] if key in guides else []
        full_norm = absolute_norm(fmpz_poly(list(word)), n)
        assert full_norm % p == 0
        oriented = []
        for weight, factors in matching:
            for ell, factor in factors:
                if ell == 2:
                    continue
                field = fmpz_mod_poly_ctx(ell)
                x = field.gen()
                lifted_factor = field(list(factor))(x**2)
                native_factor = field(list(word)).gcd(x**n + 1)
                assert lifted_factor.is_irreducible() and native_factor % lifted_factor == 0
                oriented.append((weight, ell, list(map(int, lifted_factor.coeffs()))))
        audit.append(dict(block_energies=[norm(word[::2]), norm(word[1::2])],
                          norm_cofactor=full_norm // p, matched=bool(matching),
                          oriented_core_factors=oriented))
    result.update(native_lll_upper=upper, independent_minimum=energy, independent_nodes=nodes,
                  full_shell_size=2*n*len(orbits), root_orbits=len(orbits), orbit_checks=audit)
    return result


if __name__ == "__main__":
    result = replay(*DEFAULT)
    assert result["best_by_least_core_norm"] == {1: 12, 97: 10}
    assert result["price"] == result["independent_minimum"] == 10 and result["root_orbits"] == 2
    assert all(row["matched"] and all(row["block_energies"]) for row in result["orbit_checks"])
    print(json.dumps(result, indent=2))
