"""Exact native interval inversion with one integer nuisance coordinate.

Run python3 experiments/native_interval_inverse.py. The default replay exhausts
all centers on a small example and joins two disjoint physical blocks by
sweeping a larger split prime in certified intervals. Both searches use only
the displayed inputs, support sets and energy budgets.

For a custom query use --instance N P OMEGA --sites I,J --scale K
--radius R --width T --center G. Supply a prime P; the driver checks the
root order. EMPTY is issued only under the exact Gram--Schmidt certificate.
"""

import argparse
import json
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from deterministic_gram_lll import lll_basis, nearest_integer
from exact_svp import ldl, matmul, transpose


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


@dataclass(frozen=True)
class Answer:
    status: str
    digits: tuple = ()
    displacement: int = 0


class NativeInterval:
    """Reusable certificate for eval(u) = center + scale*t modulo the prime."""

    def __init__(self, prime, weights, scale, radius, width):
        if not weights or radius < 0 or width < 0 or scale % prime == 0:
            raise ValueError("invalid support, energy, width or scale")
        self.prime = prime
        self.weights = tuple(weights)
        self.scale = scale % prime
        self.inverse = pow(scale, -1, prime)
        self.radius = radius
        self.width = width
        self.stretch = max(1, width)
        self.bound = self.stretch**2 * radius + width**2
        dimension = len(weights) + 1
        # Rows are a basis of the homogeneous lattice in the metric (T*u,t).
        rows = []
        for i, weight in enumerate(weights):
            row = [0] * dimension
            row[i] = self.stretch
            row[-1] = (weight * self.inverse) % prime
            rows.append(tuple(row))
        rows.append((0,) * len(weights) + (prime,))
        gram = matmul(rows, transpose(rows))
        change = lll_basis(gram)  # certified unimodular, delta = 3/4
        self.rows = matmul(transpose(change), rows)
        mu, self.lengths = ldl(matmul(self.rows, transpose(self.rows)))
        self.orthogonal = []
        for i, row in enumerate(self.rows):
            self.orthogonal.append(
                tuple(
                    a - sum(mu[i][k] * self.orthogonal[k][j] for k in range(i))
                    for j, a in enumerate(row)
                )
            )
        assert all(dot(v, v) == norm for v, norm in zip(self.orthogonal, self.lengths))
        self.certified = min(self.lengths) > 4 * self.bound
        self.obstruction = None
        if not self.certified:
            digits, displacement = self.unpack(self.rows[0])
            assert (dot(weights, digits) - self.scale * displacement) % prime == 0
            assert any(digits) or displacement
            assert dot(self.rows[0], self.rows[0]) <= 2 ** len(weights) * 4 * self.bound
            self.obstruction = (digits, displacement)

    def unpack(self, row):
        assert all(x % self.stretch == 0 for x in row[:-1])
        return tuple(x // self.stretch for x in row[:-1]), row[-1]

    def query(self, center):
        if not self.certified:
            return Answer("UNKNOWN")
        # The desired coset is the homogeneous lattice minus this target.
        residual = [0] * len(self.weights) + [center * self.inverse % self.prime]
        for row, orthogonal, norm in reversed(
            list(zip(self.rows, self.orthogonal, self.lengths))
        ):
            multiplier = nearest_integer(dot(residual, orthogonal) / norm)
            residual = [a - multiplier * b for a, b in zip(residual, row)]
        digits, displacement = self.unpack(tuple(-x for x in residual))
        assert (
            dot(self.weights, digits) - center - self.scale * displacement
        ) % self.prime == 0
        if dot(digits, digits) <= self.radius and abs(displacement) <= self.width:
            return Answer("UNIQUE", digits, displacement)
        return Answer("EMPTY")


def exhaustive_control():
    n, prime, omega = 8, 97, 8
    assert pow(omega, n, prime) == prime - 1
    totals = Counter()
    ambiguous_unknown = 0
    for sites in ((0,), (1,), (0, 2)):
        weights = [pow(omega, i, prime) for i in sites]
        for width in (0, 1, 2, 8, 19):
            for radius in (1, 2):
                scale = pow(omega, 3, prime)
                decoder = NativeInterval(prime, weights, scale, radius, width)
                expected = [[] for _ in range(prime)]
                cap = isqrt(radius)
                for digits in product(range(-cap, cap + 1), repeat=len(sites)):
                    if dot(digits, digits) <= radius:
                        for t in range(-width, width + 1):
                            expected[(dot(digits, weights) - scale * t) % prime].append(
                                (digits, t)
                            )
                for center, possible in enumerate(expected):
                    actual = decoder.query(center)
                    totals[actual.status] += 1
                    if actual.status == "UNKNOWN":
                        assert decoder.obstruction is not None
                        ambiguous_unknown += len(possible) > 1
                    elif actual.status == "EMPTY":
                        assert not possible
                    else:
                        assert possible == [(actual.digits, actual.displacement)]
    assert set(totals) == {"EMPTY", "UNIQUE", "UNKNOWN"} and ambiguous_unknown
    return {
        "n": n,
        "p": prime,
        "root": omega,
        "all_center_queries": sum(totals.values()),
        "outcomes": dict(totals),
        "genuinely_ambiguous_unknown": ambiguous_unknown,
    }


def choose_interval(prime, weights, scales, radius):
    """Largest certified dyadic width among the input scales and tested widths."""
    best = None
    tests = 0
    for scale in scales:
        width = 1
        # Test every dyadic width, so success need not be monotone under LLL.
        while 2 * width + 1 <= prime:
            decoder = NativeInterval(prime, weights, scale, radius, width)
            tests += 1
            if decoder.certified and (best is None or width > best.width):
                best = decoder
            width *= 2
    if best is None:
        raise ValueError("no certified interval in the fixture")
    return best, tests


def sweep_join():
    # First two coordinates and the remaining root powers as the scale menu.
    # The prime is the larger prime divisor of 2^32+1. No witness or shared
    # residue is passed to the scale chooser or the two decoders.
    n, prime, omega = 32, 6700417, 2
    assert pow(omega, n, prime) == prime - 1
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    left, right = (0,), (1,)
    left_cap, right_cap = 4, 1
    weights = [pow(omega, i, prime) for i in range(n)]
    decoder, tests = choose_interval(
        prime, [weights[i] for i in left], weights[2:], left_cap
    )
    opposite = NativeInterval(
        prime, [weights[i] for i in right], decoder.scale, right_cap, 0
    )
    assert opposite.certified
    counts = Counter()
    accepted = []
    step = 2 * decoder.width + 1
    # Cover the whole normalized circle in ascending order; keep the last bin
    # at full width and discard any wrapped values already covered by the first.
    for start in range(0, prime, step):
        center = (start + decoder.width) * decoder.scale % prime
        answer = decoder.query(center)
        counts["interval_queries"] += 1
        if answer.status == "EMPTY":
            counts["empty_intervals"] += 1
            continue
        assert answer.status == "UNIQUE"
        position = start + decoder.width + answer.displacement
        if position >= prime:
            counts["wrapped_duplicates"] += 1
            continue
        residue = dot(answer.digits, decoder.weights) % prime
        assert residue == position * decoder.scale % prime
        other = opposite.query(-residue)
        counts["exact_opposite_queries"] += 1
        if other.status == "EMPTY":
            continue
        assert other.status == "UNIQUE"
        word = dict(zip(left + right, answer.digits + other.digits))
        energy = sum(x * x for x in word.values())
        if not energy:
            continue
        assert sum(weights[i] * x for i, x in word.items()) % prime == 0
        accepted.append(
            {
                "digits": list(word.values()),
                "energy": energy,
                "left_residue": residue,
                "nuisance": answer.displacement,
            }
        )
    assert accepted
    return {
        "n": n,
        "p": prime,
        "root": omega,
        "left_sites": left,
        "right_sites": right,
        "left_cap": left_cap,
        "right_cap": right_cap,
        "dyadic_scale_trials": tests,
        "chosen_scale": decoder.scale,
        "width": decoder.width,
        "residues_per_query": step,
        "counts": dict(counts),
        "native_hits": accepted,
    }


def first_shell_join():
    """Find a native three-term relation by two-site intervals and a one-site inverse."""
    n, prime, omega = 64, 65537, 13987
    assert pow(omega, n, prime) == prime - 1
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    weights = [pow(omega, i, prime) for i in range(n)]
    inverse_weights = [pow(weight, -1, prime) for weight in weights]
    opposite = NativeInterval(prime, [1], 8, 1, 0)
    assert opposite.certified
    counts = Counter()
    # Any norm-three solution is a sum of three signed units on distinct sites.
    # Rotate one site to zero, then search the other two supports in order.
    for second in range(1, n):
        scales = [weights[i] for i in range(1, 10) if i != second]
        decoder, tests = choose_interval(prime, [1, weights[second]], scales, 2)
        counts["scale_width_trials"] += tests
        counts["left_supports"] += 1
        step = 2 * decoder.width + 1
        for start in range(0, prime, step):
            counts["interval_queries"] += 1
            center = (start + decoder.width) * decoder.scale % prime
            answer = decoder.query(center)
            if answer.status == "EMPTY":
                counts["empty_intervals"] += 1
                continue
            assert answer.status == "UNIQUE"
            if start + decoder.width + answer.displacement >= prime:
                counts["wrapped_duplicates"] += 1
                continue
            if dot(answer.digits, answer.digits) != 2:
                counts["other_left_energies"] += 1
                continue
            residue = dot(decoder.weights, answer.digits) % prime
            for third in range(1, n):
                if third == second:
                    continue
                counts["exact_opposite_queries"] += 1
                other = opposite.query(-residue * inverse_weights[third] % prime)
                if other.status == "EMPTY":
                    continue
                assert other.status == "UNIQUE"
                word = {
                    0: answer.digits[0],
                    second: answer.digits[1],
                    third: other.digits[0],
                }
                assert abs(other.digits[0]) == 1
                assert sum(weights[i] * a for i, a in word.items()) % prime == 0
                assert sum(a * a for a in word.values()) == 3
                # Order 2n forbids equality up to sign between different powers
                # at positions 0..n-1, so energies one and two are impossible.
                return {
                    "n": n,
                    "p": prime,
                    "root": omega,
                    "word": word,
                    "minimum": 3,
                    "matched_residue": residue,
                    "chosen_scale": decoder.scale,
                    "width": decoder.width,
                    "residues_per_query": step,
                    "nuisance": answer.displacement,
                    "counts": dict(counts),
                }
    raise AssertionError("no three-term native word in the fixture")


def proportional_join(prime, omega, scale, left, right):
    """Eliminate the nuisance from two homogeneous relations on disjoint sites."""
    first, t = left
    second, v = right
    if not t or not v or first.keys() & second.keys():
        raise ValueError("need two nonzero nuisances and disjoint physical supports")
    for source, nuisance in (left, right):
        assert (
            sum(a * pow(omega, j, prime) for j, a in source.items()) % prime
            == scale * nuisance % prime
        )
    divisor = gcd(t, v)
    a, b = v // divisor, -t // divisor
    word = {j: a * x for j, x in first.items()} | {j: b * x for j, x in second.items()}
    energy = a * a * sum(x * x for x in first.values()) + b * b * sum(
        x * x for x in second.values()
    )
    assert energy == sum(x * x for x in word.values()) and energy > 0
    assert sum(x * pow(omega, j, prime) for j, x in word.items()) % prime == 0
    return {"primitive_coefficients": (a, b), "word": word, "energy": energy}


def unequal_nuisance_control():
    prime, omega, scale = 6700417, 2, 1
    sources = []
    for site in (1, 2):
        decoder = NativeInterval(prime, [pow(omega, site, prime)], scale, 1, 8)
        assert not decoder.certified
        (digit,), t = decoder.obstruction
        sources.append(({site: digit}, t))
    assert abs(sources[0][1]) != abs(sources[1][1])
    result = proportional_join(prime, omega, scale, *sources)
    assert result["energy"] == 5
    return {"p": prime, "root": omega, "failed_sources": sources, **result}


def blind_failure_join():
    """Get an actual native relation without an interval query or a known residue."""
    n, prime, omega = 64, 65537, 13987
    weights = [pow(omega, j, prime) for j in range(n)]
    counts = Counter()
    for scale in weights[1:10]:
        for exponent in reversed(range(prime.bit_length())):
            width = 1 << exponent
            singleton_by_nuisance = {}
            for site in range(1, n):
                decoder = NativeInterval(prime, [weights[site]], scale, 1, width)
                counts["reduced_bases"] += 1
                if decoder.obstruction is None:
                    continue
                (digit,), t = decoder.obstruction
                if abs(digit) == 1 and t:
                    singleton_by_nuisance.setdefault(abs(t), []).append(
                        ({site: digit}, t)
                    )
            if not singleton_by_nuisance:
                continue
            for second in range(1, n):
                decoder = NativeInterval(prime, [1, weights[second]], scale, 2, width)
                counts["reduced_bases"] += 1
                if decoder.obstruction is None:
                    continue
                digits, t = decoder.obstruction
                if not t or dot(digits, digits) != 2:
                    continue
                left = ({0: digits[0], second: digits[1]}, t)
                # Energy three allows only unit multipliers of these nonzero
                # sources of energies two and one, so absolute nuisances must match.
                for right in singleton_by_nuisance.get(abs(t), ()):
                    if second in right[0]:
                        continue
                    counts["matched_pairs"] += 1
                    hit = proportional_join(prime, omega, scale, left, right)
                    assert hit["energy"] == 3 and pow(omega, n, prime) == prime - 1
                    return {
                        "n": n,
                        "p": prime,
                        "root": omega,
                        "scale": scale,
                        "width": width,
                        "failed_sources": [left, right],
                        **hit,
                        "counts": dict(counts),
                    }
    raise AssertionError("no nuisance cancellation on the fixture")


def short_carrier(prime, weights):
    """Find w congruent to multiplier*weights and certify the multiplier is a unit."""
    inverse = pow(weights[0], -1, prime)
    rows = [[weight * inverse % prime for weight in weights]]
    for i in range(1, len(weights)):
        rows.append([prime * (j == i) for j in range(len(weights))])
    gram = matmul(rows, transpose(rows))
    # This basis has index p^(l-1), the index of the prescribed residue line.
    w = matmul(transpose(lll_basis(gram)), rows)[0]
    multiplier = w[0] * inverse % prime
    if dot(w, w) >= prime**2:
        return None
    assert multiplier and all(
        (v - multiplier * h) % prime == 0 for v, h in zip(w, weights)
    )
    return w, multiplier


def hyperplane_minimum(w, target, cap=None):
    """Minimum Euclidean norm on an integral one- or two-coordinate equality."""
    if len(w) == 1:
        if target % w[0]:
            return None
        candidate = (target // w[0],)
    else:
        a, b = w
        divisor = gcd(a, b)
        if target % divisor:
            return None
        if b == 0:
            candidate = (target // a, 0)
        else:
            step_x, step_y = b // divisor, -a // divisor
            m = abs(step_x)
            x = 0 if m == 1 else (target // divisor) * pow(a // divisor, -1, m) % m
            y = (target - a * x) // b
            shift = nearest_integer(
                Fraction(-(step_x * x + step_y * y), step_x**2 + step_y**2)
            )
            candidate = (x + shift * step_x, y + shift * step_y)
    assert dot(candidate, w) == target
    return candidate if cap is None or dot(candidate, candidate) <= cap else None


def calibrated_pair(
    prime, all_weights, left, right, fixed, carrier, left_cap=1, right_cap=1
):
    """Join disjoint free blocks against a nonzero fixed physical exterior."""
    if (
        not any(fixed.values())
        or set(left) & set(right)
        or set(fixed) & (set(left) | set(right))
    ):
        raise ValueError("the two blocks and nonzero fixed exterior must be disjoint")
    if left_cap < 0 or right_cap < 0:
        raise ValueError("energy budgets must be nonnegative")
    if carrier is None:
        return "UNKNOWN", None
    w, multiplier = carrier
    scale = -pow(multiplier, -1, prime) % prime
    width = isqrt(left_cap * dot(w, w))
    center = -sum(all_weights[i] * a for i, a in fixed.items())
    decoder = NativeInterval(
        prime, [all_weights[i] for i in right], scale, right_cap, width
    )
    answer = decoder.query(center)
    if answer.status != "UNIQUE":
        return answer.status, None
    if len(w) <= 2:
        digits = hyperplane_minimum(w, answer.displacement, left_cap)
        if digits is None:
            return "LEFT_EMPTY", None
    else:
        # A point inverse prices the entire left block. The recovered integer
        # value must agree with the nuisance exactly, even across residue wraps.
        point = NativeInterval(
            prime, [all_weights[i] for i in left], scale, left_cap, 0
        )
        result = point.query(-scale * answer.displacement)
        if result.status == "UNKNOWN":
            return "UNKNOWN", None
        if result.status == "EMPTY" or dot(w, result.digits) != answer.displacement:
            return "LEFT_EMPTY", None
        digits = result.digits
    word = dict(fixed)
    word.update(zip(left, digits))
    word.update(zip(right, answer.digits))
    word = {i: a for i, a in word.items() if a}
    assert word and sum(all_weights[i] * a for i, a in word.items()) % prime == 0
    energy = sum(a * a for a in word.values())
    assert energy <= sum(a * a for a in fixed.values()) + left_cap + right_cap
    return "HIT", {
        "word": word,
        "energy": energy,
        "left": left,
        "right": right,
        "row": w,
        "multiplier": multiplier,
        "scale": scale,
        "width": width,
        "center": center % prime,
        "nuisance": answer.displacement,
    }


def calibrated_join():
    n, prime, omega = 64, 65537, 13987
    weights = [pow(omega, i, prime) for i in range(n)]
    assert pow(omega, n, prime) == prime - 1
    # Any energy-three solution consists of three signed units. Pin one at
    # +1 by a signed rotation. The other two lie in two blocks or in one pair.
    fixed = {0: 1}
    blocks = [tuple(range(i, min(i + 2, n))) for i in range(1, n, 2)]
    counts = Counter()
    unresolved = []
    for left in blocks:
        carrier = short_carrier(prime, [weights[i] for i in left])
        counts["calibrated_left_blocks"] += 1
        for right in blocks:
            if left == right:
                continue
            status, hit = calibrated_pair(prime, weights, left, right, fixed, carrier)
            counts[status] += 1
            if status == "UNKNOWN":
                unresolved.extend((i, j) for i in left for j in right)
            if hit:
                assert hit["energy"] == 3
                return {
                    "n": n,
                    "p": prime,
                    "root": omega,
                    "pinned": fixed,
                    **hit,
                    "block_outcomes": dict(counts),
                    "singleton_fallback_used": False,
                }
    # Unit budgets justify this fallback. It would not cover a general mixed
    # higher-energy left block. Include within-block pairs omitted above.
    remaining = {tuple(sorted(pair)) for pair in unresolved}
    remaining.update(block for block in blocks if len(block) == 2)
    for i, j in sorted(remaining):
        status, hit = calibrated_pair(
            prime, weights, (i,), (j,), fixed, short_carrier(prime, [weights[i]])
        )
        counts["singleton_" + status] += 1
        if hit:
            return {
                "n": n,
                "p": prime,
                "root": omega,
                "pinned": fixed,
                **hit,
                "block_outcomes": dict(counts),
                "singleton_fallback_used": True,
            }
        if status == "UNKNOWN":
            for x, y in product((-1, 1), repeat=2):
                counts["exact_singleton_fallback_checks"] += 1
                if (1 + weights[i] * x + weights[j] * y) % prime == 0:
                    return {
                        "n": n,
                        "p": prime,
                        "root": omega,
                        "pinned": fixed,
                        "word": {0: 1, i: x, j: y},
                        "energy": 3,
                        "block_outcomes": dict(counts),
                        "singleton_fallback_used": True,
                    }
    raise AssertionError("exhausted the signed three-term search on the fixture")


def calibrated_failure_repair():
    """Reconstruct a physical word using only a failed right row and its left carrier."""
    n, prime, omega = 64, 65537, 13987
    assert pow(omega, n, prime) == prime - 1
    weights = [pow(omega, i, prime) for i in range(n)]
    counts = Counter()
    anchor = None
    for site in range(1, n):
        for sign in (-1, 1):
            counts["binomial_anchor_checks"] += 1
            if (2 + sign * weights[site]) % prime == 0:
                anchor = {0: 2, site: sign}
    assert anchor is not None
    incumbent = sum(x * x for x in anchor.values())
    for j in range(1, n):
        carrier = short_carrier(prime, [1, weights[j]])
        counts["calibrated_left_blocks"] += 1
        if carrier is None:
            continue
        w, multiplier = carrier
        scale = -pow(multiplier, -1, prime) % prime
        # Energy two calibrates the bin only. The equation below is solved
        # without a cap, including nuisance values outside this interval.
        width = isqrt(2 * dot(w, w))
        for i in range(1, n):
            if i == j:
                continue
            decoder = NativeInterval(prime, [weights[i]], scale, 1, width)
            counts["right_reductions"] += 1
            if decoder.certified:
                counts["certified_right"] += 1
                continue
            counts["failed_right"] += 1
            (digit,), nuisance = decoder.obstruction
            improvements = []
            for sign in (-1, 1):
                counts["signed_equations"] += 1
                target = sign * nuisance
                left = hyperplane_minimum(w, target)
                if left is None:
                    counts["inconsistent_equations"] += 1
                    continue
                word = {
                    index: x for index, x in zip((0, j, i), (*left, sign * digit)) if x
                }
                assert word and dot(left, w) == target
                assert sum(x * weights[index] for index, x in word.items()) % prime == 0
                energy = sum(x * x for x in word.values())
                counts["verified_native_words"] += 1
                if energy < incumbent:
                    improvements.append(
                        {"right_sign": sign, "word": word, "energy": energy}
                    )
            if improvements:
                # Every energy-one or -two word has nonzero residue by the root order.
                assert min(hit["energy"] for hit in improvements) == 3
                return {
                    "n": n,
                    "p": prime,
                    "root": omega,
                    "anchor": anchor,
                    "incumbent_energy": incumbent,
                    "left_sites": [0, j],
                    "right_site": i,
                    "row": w,
                    "multiplier": multiplier,
                    "scale": scale,
                    "width": width,
                    "right_digit": digit,
                    "nuisance": nuisance,
                    "improvements": improvements,
                    "counts": dict(counts),
                }
    raise AssertionError("no improving calibrated failure on the fixture")


def audit_hyperplanes():
    checks = 0
    for w in product(range(-3, 4), repeat=2):
        if w == (0, 0):
            continue
        for target in range(-10, 11):
            cap = 5
            brute = min(
                (
                    dot(x, x)
                    for x in product(range(-2, 3), repeat=2)
                    if dot(w, x) == target and dot(x, x) <= cap
                ),
                default=None,
            )
            actual = hyperplane_minimum(w, target, cap)
            assert (None if actual is None else dot(actual, actual)) == brute
            checks += 1
    return checks


def custom_query(args):
    n, prime, omega = args.instance
    if n < 1 or n & (n - 1) or prime < 3 or pow(omega, n, prime) != prime - 1:
        raise ValueError(
            "expected a dyadic degree and a root of order 2n in the supplied prime field"
        )
    sites = tuple(map(int, args.sites.split(",")))
    if len(set(sites)) != len(sites) or any(i < 0 or i >= n for i in sites):
        raise ValueError("expected distinct physical sites in 0..n-1")
    weights = tuple(pow(omega, i, prime) for i in sites)
    decoder = NativeInterval(prime, weights, args.scale, args.radius, args.width)
    result = decoder.query(args.center)
    gate = min(decoder.lengths)
    output = {
        "status": result.status,
        "sites": sites,
        "minimum_gs_squared_scaled": [gate.numerator, gate.denominator],
        "required_strict_lower_bound": 4 * decoder.bound,
    }
    if result.status == "UNIQUE":
        output.update(
            digits=result.digits,
            physical_energy=dot(result.digits, result.digits),
            residue=dot(weights, result.digits) % prime,
            nuisance=result.displacement,
        )
    if result.status == "UNKNOWN":
        output["homogeneous_obstruction"] = decoder.obstruction
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", nargs=3, type=int, metavar=("N", "P", "OMEGA"))
    parser.add_argument("--sites", default="0")
    parser.add_argument("--scale", type=int, default=1)
    parser.add_argument("--radius", type=int, default=1)
    parser.add_argument("--width", type=int, default=0)
    parser.add_argument("--center", type=int, default=0)
    args = parser.parse_args()
    if args.instance:
        report = custom_query(args)
    else:
        report = {
            "exhaustive": exhaustive_control(),
            "radix_join": sweep_join(),
            "native_first_shell": first_shell_join(),
            "blind_failure_join": blind_failure_join(),
            "one_bin_calibration": calibrated_join(),
            "calibrated_failure_repair": calibrated_failure_repair(),
            "audited_hyperplanes": audit_hyperplanes(),
            "unequal_nuisances": unequal_nuisance_control(),
        }
    print(json.dumps(report, indent=2))
