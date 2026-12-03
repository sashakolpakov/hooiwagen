"""Price products of two Gaussian lines over a native split prime.

The default degree-32 fixture was selected by factoring norms of trial words
made from binomial products. Its acquisition algorithm takes only n, p and
omega. An independent signed-support check certifies its original minimum.
Requires python-flint. Run with --help for energy bounds on other inputs.
"""
import argparse
from itertools import combinations, product
import json
from math import gcd, isqrt

from flint import fmpz, fmpz_mat


FIXTURE = (32, 40420481, 29568286)


def rotate(word, exponent):
    """Multiply by Y^exponent with Y^m = -1."""
    m = len(word)
    exponent %= 2 * m
    return tuple(word[(i - exponent) % m] * (-1 if (i - exponent) // m % 2 else 1)
                 for i in range(m))


def energy(word):
    return sum(value * value for value in word)


def evaluate(word, root, prime):
    result = 0
    for value in reversed(word):
        result = (result * root + value) % prime
    return result


def seed_pool(n, p, omega):
    rows = [[int(i == j) for j in range(n)] + [pow(omega, i, p)] for i in range(n)]
    rows.append([0] * n + [p])
    basis = fmpz_mat(rows)
    reduced, change = basis.lll(delta=0.75, eta=0.51, transform=True)
    assert change * basis == reduced and abs(change.det()) == 1
    seeds = {(1,) + (0,) * (n // 2 - 1)}
    # A multiple of the unit seed also supplies an upper bound if no reduced
    # row has zero last coordinate. The runtime depends on the numerical cap.
    best_anchor = p * p
    zero_rows = 0
    for row in reduced.tolist():
        word = tuple(map(int, row[:-1]))
        last = int(row[-1])
        assert evaluate(word, omega, p) == last % p
        seeds.update((word[::2], word[1::2]))
        if not last and any(word):
            zero_rows += 1
            best_anchor = min(best_anchor, energy(word))
    return seeds, best_anchor, zero_rows


def gaussian_quotient(numerator, denominator):
    """Real and imaginary numerators and positive norm denominator."""
    a, b = numerator
    c, d = denominator
    return a * c + b * d, b * c - a * d, c * c + d * d


def gaussian_gcd(a, b):
    while b != (0, 0):
        real, imag, norm = gaussian_quotient(a, b)
        x = (2 * real + norm) // (2 * norm)
        y = (2 * imag + norm) // (2 * norm)
        remainder = (a[0] - x * b[0] + y * b[1], a[1] - x * b[1] - y * b[0])
        a, b = b, remainder
    return a


def primitive_gaussian_vector(word):
    """Divide the Gaussian coordinates by their gcd to saturate a Q(i)-line."""
    half = len(word) // 2
    pairs = tuple(zip(word[:half], word[half:]))
    divisor = (0, 0)
    for value in pairs:
        divisor = gaussian_gcd(divisor, value)
        if energy(divisor) == 1:
            break
    if divisor == (0, 0):
        return None
    coordinates = [gaussian_quotient(value, divisor) for value in pairs]
    assert all(a % norm == b % norm == 0 for a, b, norm in coordinates)
    return tuple(value[j] // value[2] for j in (0, 1) for value in coordinates)


def apply_binomial(word, move):
    j, sign, exponent = move
    if exponent == 1:
        return tuple(x + sign * y for x, y in zip(word, rotate(word, j)))
    # (1+sign*Y^j) * sum_k (-sign*Y^j)^k = 2. The factor 2 is an
    # invertible Gaussian rational scalar, so this is the exact inverse line.
    result = [0] * len(word)
    for k in range(len(word) // gcd(len(word), j)):
        coefficient = (-sign) ** k
        for i, value in enumerate(rotate(word, k * j)):
            result[i] += coefficient * value
    return tuple(result)


def expand(seeds, moves):
    return seeds | {apply_binomial(word, move) for word in seeds for move in moves}


def single_generator_powers(seeds, moves, cap):
    """Enumerate every single-binomial line that can meet this energy cap.

    For M=m/gcd(m,j)>=4, the automorphism Y->Y^(1+M) fixes Q(i)
    and negates Y^j. At least a quarter of the embeddings give the ratio
    of the conjugate binomial to itself absolute value >=2. Comparing
    heights with a nonzero integral word in the line bounds |exponent| by
    4 log2((1+cap)(1+energy(seed))). A signed root phase has height zero.
    """
    charts = set(seeds)
    powers_tried = 0
    max_exponent = 0
    for seed in seeds:
        if not any(seed):
            continue
        bound = 4 * ((1 + cap) * (1 + energy(seed))).bit_length()
        max_exponent = max(max_exponent, bound)
        for move in moves:
            if len(seed) // gcd(len(seed), move[0]) <= 2:
                continue  # The binomial already belongs to Q(i).
            word = seed
            for _ in range(bound):
                word = apply_binomial(word, move)
                charts.add(word)
                powers_tried += 1
    return charts, powers_tried, max_exponent


def component_words(charts, cap):
    primaries = {primitive_gaussian_vector(word) for word in charts} - {None}
    words = set()
    for primitive in primaries:
        cost = energy(primitive)
        if cost > cap:
            continue
        times_i = rotate(primitive, len(primitive) // 2)
        radius_squared = cap // cost
        radius = isqrt(radius_squared)
        for a in range(-radius, radius + 1):
            max_b = isqrt(radius_squared - a * a)
            for b in range(-max_b, max_b + 1):
                if a or b:
                    words.add(tuple(a * x + b * y for x, y in zip(primitive, times_i)))
    return words


def price_charts(charts, n, p, omega, cap):
    """Join arbitrary signed rotations of entire saturated Gaussian lines."""
    m = n // 2
    eta = omega * omega % p
    rotations = [pow(eta, j, p) for j in range(2 * m)]

    def orbit_key(residue):
        return min(rotation * residue % p for rotation in rotations)

    words = component_words(charts, cap)
    records = [(word, energy(word), evaluate(word, eta, p)) for word in sorted(words)]
    cheapest = {}
    for record in records:
        key = orbit_key(record[2])
        if key not in cheapest or record[1] < cheapest[key][1]:
            cheapest[key] = record
    best = None
    best_price = cap + 1
    if 0 in cheapest:
        pure, best_price, _ = cheapest[0]
        best = (pure, (0,) * m)
    for y, y_price, residue in records:
        target = -omega * residue % p
        left = cheapest.get(orbit_key(target))
        if left is None:
            continue
        x, x_price, x_residue = left
        if x_price + y_price >= best_price:
            continue
        j = next(j for j, scale in enumerate(rotations) if scale * x_residue % p == target)
        best, best_price = (rotate(x, j), y), x_price + y_price
    result = {"carriers": len(charts), "component_words_before_rotations": len(words),
              "residue_orbits": len(cheapest), "price": None, "word": None}
    if best is not None:
        word = tuple(value for pair in zip(*best) for value in pair)
        assert evaluate(word, omega, p) == 0 and 0 < energy(word) == best_price <= cap
        result.update(price=best_price, word=word,
                      half_supports=[sum(value != 0 for value in half) for half in best])
    return result


def signed_subsets(powers, size, p):
    for sites in combinations(range(len(powers)), size):
        for signs in product((-1, 1), repeat=size):
            residue = sum(s * powers[i] for i, s in zip(sites, signs)) % p
            yield residue, sites, signs


def check_small_native_shells(n, p, omega, through):
    """Through energy seven a word has at most one doubled coordinate."""
    powers = [pow(omega, i, p) for i in range(n)]
    counts = {"left_unit_records": 0, "right_unit_records": 0, "doubled_digit_tests": 0}

    def hit(cost, coordinates):
        word = [0] * n
        for i, sign in coordinates:
            word[i] = sign
        assert evaluate(word, omega, p) == 0 and energy(word) == cost
        return {"through": through, "lower_bound": cost, "exact_minimum": cost,
                "witness": word, **counts}

    for cost in range(1, through + 1):
        left_size = cost // 2
        left = {}
        for residue, sites, signs in signed_subsets(powers, left_size, p):
            counts["left_unit_records"] += 1
            last = sites[-1] if sites else -1
            if residue not in left or last < left[residue][0]:
                left[residue] = last, sites, signs
        for residue, sites, signs in signed_subsets(powers, cost - left_size, p):
            counts["right_unit_records"] += 1
            match = left.get(-residue % p)
            if match and match[0] < sites[0]:
                return hit(cost, list(zip(match[1], match[2])) + list(zip(sites, signs)))
        if cost >= 4:
            for residue, sites, signs in signed_subsets(powers, cost - 4, p):
                for i in range(n):
                    if i in sites:
                        continue
                    for doubled in (-2, 2):
                        counts["doubled_digit_tests"] += 1
                        if (residue + doubled * powers[i]) % p == 0:
                            return hit(cost, list(zip(sites, signs)) + [(i, doubled)])
    return {"through": through, "lower_bound": through + 1, "exact_minimum": None, **counts}


def run(n, p, omega, cap=None, audit_through=7):
    if n < 4 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("expected a dyadic degree >=4, a split odd prime and a root of order 2n")
    if not 0 <= audit_through <= 7 or (cap is not None and cap < 1):
        raise ValueError("expected a positive energy cap and audit threshold from 0 to 7")
    m = n // 2
    seeds, anchor, zero_rows = seed_pool(n, p, omega)
    cap = anchor if cap is None else cap
    moves = [(j, sign, exponent) for j in range(1, m // 2 + 1)
             for sign in (-1, 1) for exponent in (1, -1)]
    once = expand(seeds, moves)
    unit_pairs = [(a, b) for a in moves if a[2] == 1 for b in moves
                  if b[2] == -1 and (a[0] & -a[0]) == (b[0] & -b[0])]
    with_units = once | {apply_binomial(apply_binomial(v, a), b)
                         for v in seeds for a, b in unit_pairs}
    powers, powers_tried, max_exponent = single_generator_powers(seeds, moves, cap)
    twice = expand(once, moves)
    result = {"native": [n, p, omega], "energy_cap": cap, "anchor_upper": anchor,
              "zero_syndrome_rows": zero_rows}
    stages = (("seeds", seeds), ("one_binomial", once),
              ("one_including_circular_units", with_units),
              ("one_generator_all_powers", powers), ("two_binomials", twice))
    for name, charts in stages:
        result[name] = price_charts(charts, n, p, omega, cap)
    result["one_generator_all_powers"].update(powers_tried=powers_tried,
                                               max_exponent_per_sign=max_exponent)
    audit = check_small_native_shells(n, p, omega, audit_through)
    result["independent_native_check"] = audit
    result["certified_global_minimum"] = audit["exact_minimum"]
    prices = [result[name]["price"] for name, _ in stages if result[name]["price"] is not None]
    if prices and min(prices) == audit["lower_bound"]:
        result["certified_global_minimum"] = audit["lower_bound"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", nargs="*", type=int, metavar="N_P_ROOT",
                        help="supply n p omega, or omit for the degree-32 fixture")
    parser.add_argument("--energy-cap", type=int, help="otherwise use the initial native anchor energy")
    parser.add_argument("--audit-through", type=int, choices=range(8), default=7,
                        help="independent lower-shell check; use 0 to skip")
    args = parser.parse_args()
    if args.native and len(args.native) != 3:
        parser.error("expected three integers: n p omega")
    native = tuple(args.native) if args.native else FIXTURE
    result = run(*native, cap=args.energy_cap, audit_through=args.audit_through)
    if native == FIXTURE and args.energy_cap is None and args.audit_through == 7:
        stages = ("seeds", "one_binomial", "one_including_circular_units",
                  "one_generator_all_powers", "two_binomials")
        assert [result[name]["price"] for name in stages] == [10, 10, 10, 10, 8]
        assert result["two_binomials"]["half_supports"] == [4, 4]
        assert result["certified_global_minimum"] == 8
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
