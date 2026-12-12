"""Compare unit-anchored Gaussian tower cuts at a degree-eight native prime.

Run python3 experiments/odd_prime_tower_replay.py for the selected fixture.
The fixture was found by factoring norms of trial odd-binomial words. Search
uses only p and omega. A separate coefficient-shell enumeration checks the
global minimum and a lower bound for all products of dyadic binomials.
Requires python-flint.
"""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from math import isqrt

from flint import fmpz, fmpz_poly

from multiplicative_gaussian_replay import (
    apply_binomial, energy, evaluate, gaussian_quotient, price_charts,
)
from multiplicative_tower_cut import multiply


FIXTURE = (4049, 2168)
UNIT = (1, 0, 0, 0)


def first_chart_price(charts, prime, root):
    attempts = []
    cap = 1
    while True:
        result = price_charts(charts, 8, prime, root, cap)
        attempts.append({"energy_cap": cap, "component_words": result["component_words_before_rotations"],
                         "residue_orbits": result["residue_orbits"]})
        if result["word"] is not None:
            return {"attempts": attempts, **result}
        # The unit chart contains p, so its first hit has energy at most p^2.
        cap = min(2 * cap, prime * prime)


def carrier_menus():
    dyadic = {UNIT}
    moves = list(product(range(1, 4), (-1, 1), (-1, 1)))
    for _ in range(2):
        dyadic |= {apply_binomial(word, move) for word in dyadic for move in moves}

    odd = {UNIT}
    for j, sign in product(range(1, 4), (-1, 1)):
        carrier = [2, 0, 0, 0]
        carrier[j] = sign
        odd.add(tuple(carrier))
    return dyadic, odd


def half_ball(cap):
    """Enumerate each integer half-word directly from its coefficient budget."""
    def descend(prefix, remaining):
        if len(prefix) == 4:
            yield prefix
            return
        radius = isqrt(remaining)
        for digit in range(-radius, radius + 1):
            yield from descend(prefix + (digit,), remaining - digit * digit)

    yield from descend((), cap)


def dyadic_necessary(word):
    """A dyadic word divided by its Y -> -Y conjugate must be a unit.

    Odd valuations cancel: the Gaussian scalar is fixed and 1 +/- Y^j
    has norm a power of two. The unique dyadic prime is fixed as well.
    For an integral word w the conjugate ratio is w^2/(w*tau(w)). The
    denominator is Gaussian; test divisibility of its two Gaussian
    coordinate numerators exactly. The ratio has norm one, so being
    integral already makes it a unit.
    """
    if not any(word):
        return True
    conjugate = tuple(value if i % 2 == 0 else -value for i, value in enumerate(word))
    denominator = multiply(word, conjugate)
    numerator = multiply(word, word)
    assert denominator[1] == denominator[3] == 0
    for i in (0, 1):
        a, b, norm = gaussian_quotient((numerator[i], numerator[i + 2]),
                                       (denominator[0], denominator[2]))
        if a % norm or b % norm:
            return False
    return True


def odd_prime_witness(word):
    # The roots r and -r agree on Y^2=i. An integral word in a dyadic
    # line must have equal valuations at these two primes over 17.
    for r in (2, 8):
        assert pow(r, 4, 17) == 16
        left, right = evaluate(word, r, 17), evaluate(word, -r, 17)
        if bool(left) != bool(right):
            return {"root": r, "evaluations": [left, right]}
    return None


def native_audit(prime, root, cap):
    """Join all physical half-words independently of the carrier menus."""
    eta = root * root % prime
    groups = [defaultdict(list) for _ in range(cap + 1)]
    for word in half_ball(cap):
        groups[energy(word)][evaluate(word, eta, prime)].append((word, dyadic_necessary(word)))

    counts = Counter()
    ordinary = necessary = None
    minima = []
    inverse_root = pow(root, -1, prime)
    for cost in range(1, cap + 1):
        for left_cost in range(cost + 1):
            for residue, evens in groups[left_cost].items():
                counts["residue_lookups"] += 1
                target = -residue * inverse_root % prime
                for (even, even_pass), (odd, odd_pass) in product(evens, groups[cost - left_cost].get(target, ())):
                    counts["native_pairs_through_search"] += 1
                    word = tuple(value for pair in zip(even, odd) for value in pair)
                    assert evaluate(word, root, prime) == 0 and energy(word) == cost
                    if ordinary is None:
                        ordinary = cost
                    if cost == ordinary:
                        minima.append(word)
                    if even_pass and odd_pass and necessary is None:
                        necessary = cost
        if necessary is not None:
            break

    both = sum(all(odd_prime_witness(word[i::2]) for i in (0, 1)) for word in minima)
    either = sum(any(odd_prime_witness(word[i::2]) for i in (0, 1)) for word in minima)
    return dict(native_minimum=ordinary, native_minimizers=len(minima),
                minimum_passing_necessary_test=necessary, minimum_words=sorted(minima),
                minimizers_with_both_halves_obstructed_at_17=both,
                minimizers_with_at_least_one_half_obstructed_at_17=either,
                physical_half_words=sum(sum(map(len, bucket.values())) for bucket in groups),
                **counts)


def run(prime, root):
    if prime <= 2 or not fmpz(prime).is_prime() or pow(root, 8, prime) != prime - 1:
        raise ValueError("expected a split odd prime and a root of order sixteen")
    dyadic, odd = carrier_menus()
    baseline = first_chart_price(dyadic, prime, root)
    expanded = first_chart_price(odd, prime, root)
    audit = native_audit(prime, root, max(baseline["price"], expanded["price"]))
    minima = audit.pop("minimum_words")
    assert audit["minimum_passing_necessary_test"] <= baseline["price"]
    assert audit["native_minimum"] <= expanded["price"]
    if expanded["price"] == audit["native_minimum"]:
        assert tuple(expanded["word"]) in minima
    polynomial = fmpz_poly(list(expanded["word"]))
    norm = int(fmpz_poly([1] + [0] * 7 + [1]).resultant(polynomial))
    assert norm > 0 and norm % prime == 0
    expanded["absolute_field_norm"] = norm
    expanded["half_witnesses_at_17"] = [odd_prime_witness(expanded["word"][i::2]) for i in (0, 1)]
    exact = baseline["price"] if baseline["price"] == audit["minimum_passing_necessary_test"] else None
    return dict(native=[8, prime, root], unit_anchor=UNIT, dyadic_two_moves=baseline,
                odd_single_move=expanded, exact_all_dyadic_price=exact, independent_audit=audit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", nargs="*", type=int, metavar="P_OMEGA",
                        help="supply p and omega or omit for the selected fixture")
    args = parser.parse_args()
    if len(args.native) not in (0, 2):
        parser.error("supply p and omega together")
    native = tuple(args.native) if args.native else FIXTURE
    result = run(*native)
    if native == FIXTURE:
        audit = result["independent_audit"]
        assert result["exact_all_dyadic_price"] == 21
        assert result["odd_single_move"]["price"] == audit["native_minimum"] == 10
        assert audit["minimizers_with_both_halves_obstructed_at_17"] == audit["native_minimizers"] == 16
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
