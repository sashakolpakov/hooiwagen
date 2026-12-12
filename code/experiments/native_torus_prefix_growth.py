"""Paired quartic Newton-prefix readout on a degree-16 native lattice.

The fixture, nonminimum LLL row and binomial were selected after a small scan.
The coset consists of root twists times inverse-binomial multiples of that
row, with an additional fourth-root-of-unity multiplier in each evaluation.
The LLL basis already contains a shortest word. This is a growth and
verification replay, not a coverage claim for the native lattice family.

The second test uses a full multiplicative group at a 64-bit prime and
low-degree character forms, without a discrete-log table. Requires python-
flint for the exact native LLL call.
"""
import json
from dataclasses import asdict
from itertools import product
from math import gcd

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_torus_arithmetic import ball, positive_chart_roots
from torus_prefix_growth import price_prefixes


def block_forms(p, roots, anchor, binomial_degree, exponent_stride):
    """Inverse DFT of the coset, up to a common scalar on this root fiber."""
    m = len(roots)
    factors = [(1 + pow(x, binomial_degree, p)) % p for x in roots]
    assert all(factors)
    weights = [evaluate(anchor, x, p) * pow(b, -1, p) % p for x, b in zip(roots, factors)]
    assert all(weights)
    root_inverse = pow(roots[0], -1, p)
    binomial_inverse = pow(factors[0], -1, p)
    chars = [(x * root_inverse % p, pow(b * binomial_inverse, exponent_stride, p))
             for x, b in zip(roots, factors)]
    forms = []
    for j in range(m):
        form = {}
        for key, x, c in zip(chars, roots, weights):
            form[key] = (form.get(key, 0) + c * pow(x, -j, p) * pow(m, -1, p)) % p
        forms.append({key: c for key, c in form.items() if c})
    return forms


def at_parameter(form, exponents, p):
    total = 0
    for key, coefficient in form.items():
        for a, t in zip(key, exponents):
            coefficient = coefficient * pow(a, t, p) % p
        total = (total + coefficient) % p
    return total


def orbit(word):
    current = tuple(word)
    out = set()
    while current not in out:
        out.add(current)
        current = (-current[-1],) + current[:-1]
    return out


def native():
    n, p, omega = 16, 193, 8
    assert pow(omega, n, p) == p-1
    basis = reduce_rows(native_basis(n, p, omega), .75)
    bound = min(map(energy, basis))
    anchor_index, binomial_degree = 11, 5
    anchor = basis[anchor_index]
    assert bound == 3 and energy(anchor) > bound
    positive = positive_chart_roots(n, p, omega)
    negative = [pow(x, -1, p) for x in positive]
    m = len(positive)
    assert m == 4 and len(set(positive + negative)) == 8

    # Pin physical slot zero to each of the eight quartic unit vectors.
    # The final orbit completion also tests every rotation in the native lattice.
    exponent_stride = (p-1)//4
    sides = [block_forms(p, roots, anchor, binomial_degree, exponent_stride)
             for roots in (positive, negative)]
    nus = [pow(roots[0], m, p) for roots in (positive, negative)]
    digits = sorted(ball(4, bound-1), key=lambda pair: (pair[1], pair[0]))
    alphabets = [[(evaluate(word, nu, p), e, word) for word, e in digits] for nu in nus]
    assert all(len({v for v, _, _ in alphabet}) == len(alphabet) for alphabet in alphabets)
    # The same group parameter is used on both sides. Pinning a quartic unit
    # fixes the two remaining scalar factors without an F_p* scale search.
    unit_pivots = [block for block, e in ball(4, 1) if e == 1]
    verified = set()
    labels_agree = 0
    runs = []
    for pivot in unit_pivots:
        forms, denoms, tables = [], [], []
        for j in range(1, m):
            for s in range(2):
                scale = evaluate(pivot, nus[s], p)
                forms.append({key: scale*c % p for key, c in sides[s][j].items()})
                denoms.append(sides[s][0])
                tables.append(alphabets[s])
        # Charge each block's energy on both sides, then require identical labels.
        result = price_prefixes(p, forms, tables, 2*(bound-1), denominators=denoms, cap=32)
        assert result.status == "complete"
        runs.append(result)
        for row in result.prefixes:
            if row.labels[::2] != row.labels[1::2]:
                continue
            labels_agree += 1
            blocks = (pivot,) + row.labels[::2]
            word = tuple(x for col in zip(*blocks) for x in col)
            assert 2*(energy(word)-1) == row.energy
            if energy(word) <= bound and evaluate(word, omega, p) == 0:
                verified.add(word)

    # Independent audit. Neither these parameters nor any exhaustive shell
    # words were supplied to the Newton pricer or its native verification.
    dictionaries = [{v: block for v, _, block in alphabet} for alphabet in alphabets]
    chart_words = {}
    paired_profiles = set()
    undefined = 0
    for parameter in product(range(m), range(4)):
        rows = [[at_parameter(form, parameter, p) for form in side] for side in sides]
        if any(row[0] == 0 for row in rows):
            undefined += 1
            continue
        ratios = [[x * pow(row[0], -1, p) % p for x in row[1:]] for row in rows]
        paired_profiles.add(tuple(tuple(row) for row in ratios))
        for pivot in unit_pivots:
            scales = [evaluate(pivot, nu, p) for nu in nus]
            blocks = [pivot]
            for j in range(m-1):
                a, b = [dictionaries[s].get(scales[s]*ratios[s][j] % p) for s in range(2)]
                if a is None or a != b:
                    break
                blocks.append(a)
            else:
                word = tuple(x for col in zip(*blocks) for x in col)
                if energy(word) <= bound and evaluate(word, omega, p) == 0:
                    chart_words.setdefault(word, []).append(parameter)
    assert verified == set(chart_words) and len(verified) > 1
    completed = set().union(*(orbit(word) for word in verified))
    exhaustive = set()
    ball_words = 0
    for word, cost in ball(n, bound):
        ball_words += 1
        if cost and evaluate(word, omega, p) == 0:
            exhaustive.add(word)
    assert completed == exhaustive
    assert all(energy(word) == bound for word in exhaustive)
    assert min(len(side[0]) for side in sides) > 1
    assert len(paired_profiles) > 1
    witness = min(verified)
    return {
        "input": [n, p, omega], "lll_seed_index": anchor_index,
        "lll_seed_energy": energy(anchor), "lll_minimum_row_energy": bound,
        "binomial_degree": binomial_degree, "binomial_exponent_stride": exponent_stride,
        "parameter_grid_for_audit": [m, 4], "undefined_parameters": undefined,
        "distinct_paired_projective_profiles": len(paired_profiles),
        "denominator_terms": [len(side[0]) for side in sides],
        "quartic_digits_per_position": len(digits),
        "unit_pivot_prices": len(runs),
        "prefix_levels_first_pivot": [asdict(level) for level in runs[0].levels],
        "all_pivot_candidates_tested": sum(l.tested for run in runs for l in run.levels),
        "all_pivot_character_products": sum(l.character_products for run in runs for l in run.levels),
        "all_pivot_elimination_updates": sum(l.elimination_updates for run in runs for l in run.levels),
        "all_pivot_terminal_rows": sum(len(run.prefixes) for run in runs),
        "labels_agree": labels_agree,
        "verified_pinned_words": len(verified),
        "one_witness": {"word": witness, "parameters": chart_words[witness]},
        "verified_after_signed_rotations": len(completed), "reference_ball_visits": ball_words,
    }


def large_prime():
    # The supplied factorization of p-1 and the order tests give a Lucas
    # primality certificate as well as a generator of the full unit group.
    p = 2**64 - 2**32 + 1
    generator = 7
    factors = (2, 3, 5, 17, 257, 65537)
    assert p-1 == 2**32 * 3*5*17*257*65537
    assert pow(generator, p-1, p) == 1
    assert all(gcd(pow(generator, (p-1)//q, p)-1, p) == 1 for q in factors)
    constant, variable = (1,), (generator,)
    numerators = [{variable: 1}]
    denominators = [{constant: 1}]
    for t in range(2, 8):
        numerators.append({variable: 1, constant: t})
        denominators.append({constant: 1, variable: t})
    alphabet = [(j, j*j, j) for j in range(4)]
    result = price_prefixes(p, numerators, [alphabet]*len(numerators), 12,
                            denominators=denominators, cap=32)
    assert result.status == "complete"
    # The first reading gives u itself, so every final check uses one of
    # the nonzero digits, regardless of the multiplicative order of u.
    verified = []
    for row in result.prefixes:
        u = row.labels[0]
        if u and all((1+t*u) % p and (1+t*u)*digit % p == (u+t) % p
                     for t, digit in zip(range(2, 8), row.labels[1:])):
            verified.append(row.labels)
    assert verified == [(1,)*7]
    # Individual polynomials involve only 1 and u, so after j positions
    # every prefix through this alphabet has degree at most 3j.
    assert all(level.columns <= 3*(level.position+1)+1 for level in result.levels)
    return {"prime": p, "group_order": p-1, "verified": verified,
            "maximum_level_columns": max(l.columns for l in result.levels),
            "terminal_rank": len(result.prefixes)}


if __name__ == "__main__":
    print(json.dumps({"native": native(), "large_prime": large_prime()}, indent=2))
