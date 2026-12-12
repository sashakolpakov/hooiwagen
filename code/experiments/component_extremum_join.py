"""Join independently exposed half-words and certify whole-ball exposure.

Run python3 experiments/component_extremum_join.py. The native search uses a
binary pigeonhole cap and an input-derived score grid. After it returns, the
independent native_cofactor.py replay supplies the complete shortest shell.
"""

from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
import subprocess
import sys


def norm(word):
    return sum(z * z for z in word)


def dot(row, word):
    return sum(c * z for c, z in zip(row, word))


def score_row(heights, resolution, prime):
    return [(resolution * a + prime // 2) // prime for a in heights]


def bit_halves(size, bit):
    return tuple([i for i in range(size) if i >> bit & 1 == side]
                 for side in (0, 1))


def extremize(indices, heights, weights, bound):
    """Exact min and max (integer height, sparse witness) per energy and score."""
    table = {(0, 0): ((0, ()), (0, ()))}
    for i in indices:
        after = dict(table)  # Zero at coordinate i.
        for (energy, score), (low, high) in table.items():
            radius = isqrt(bound - energy)
            for digit in range(-radius, radius + 1):
                if digit == 0:
                    continue
                key = energy + digit * digit, score + weights[i] * digit
                delta = heights[i] * digit
                entry = ((i, digit),)
                first = low[0] + delta, low[1] + entry
                last = high[0] + delta, high[1] + entry
                if key in after:
                    old_low, old_high = after[key]
                    first, last = min(first, old_low), max(last, old_high)
                after[key] = first, last
        table = after
    return table


def cheapest_residues(table, prime):
    by_residue = {}
    for (energy, score), extrema in table.items():
        for height, entries in extrema:
            key = height % prime, bool(energy)
            record = energy, score, height, entries
            if key not in by_residue or record < by_residue[key]:
                by_residue[key] = record
    return by_residue


def first_join(prime, root, n):
    assert n & (n - 1) == 0 and pow(root, n, prime) == prime - 1
    assert (1 << n) > prime  # Two binary words differ by a native word of cost <= n.
    heights = [(pow(root, i, prime) + prime // 2) % prime - prime // 2
               for i in range(n)]
    attempts = 0
    for bound in range(1, n + 1):
        for exponent in range(n.bit_length() + 3):  # 1 through 8n.
            resolution = 1 << exponent
            weights = score_row(heights, resolution, prime)
            for bit in range(n.bit_length() - 1):
                attempts += 1
                left, right = [cheapest_residues(extremize(group, heights, weights, bound), prime)
                               for group in bit_halves(n, bit)]
                for (residue, nonzero), u in sorted(left.items()):
                    for other_nonzero in (False, True):
                        v = right.get((-residue % prime, other_nonzero))
                        if v is None or not (nonzero or other_nonzero) or u[0] + v[0] > bound:
                            continue
                        entries = dict(u[3] + v[3])
                        word = tuple(entries.get(i, 0) for i in range(n))
                        assert 0 < norm(word) == u[0] + v[0] <= bound
                        assert dot(heights, word) == u[2] + v[2] and dot(heights, word) % prime == 0
                        return heights, word, (bound, resolution, bit, u[:3], v[:3], attempts)
    raise AssertionError("no native hit on the declared grid")


def reference_minima(n, prime, root):
    source = Path(__file__).with_name("native_cofactor.py")
    ref = json.loads(subprocess.check_output([sys.executable, str(source)], text=True))
    assert ref["status"] == "PASS" and (n, prime, root) == (
        ref["degree"], ref["prime"], ref["root_of_order_128"])
    entries = dict(ref["representative"])
    word = tuple(entries.get(i, 0) for i in range(n))
    minima = set()
    for _ in range(2 * n):
        minima.add(word)
        word = (-word[-1],) + word[:-1]
    assert len(minima) == ref["complete_minimum_count"] and ref["scalar_orbit_count"] == 1
    return minima, ref["minimum_squared_norm"]


def corners_at(score, left, right, bound):
    # The convex hull of the Cartesian product of two finite real sets
    # is their interval rectangle. Include every feasible split of the cap.
    corners = set()
    for (energy, part_score), left_extrema in left.items():
        for other_energy in range(bound - energy + 1):
            right_extrema = right.get((other_energy, score - part_score), ())
            corners.update((a, c) for a, _ in left_extrema for c, _ in right_extrema)
    return corners


def support_interval(pair, corners, sign, prime):
    """Intersect exact half-lines for maximizing sign*(A+t*C), admitting ties."""
    a, c = pair
    lower = upper = None
    for left, right in corners:
        slope, rhs = sign * (c - right), sign * (left - a)
        if slope == 0:
            if rhs > 0:
                return None
        else:
            cut = Fraction(rhs, slope)
            if slope > 0 and (lower is None or cut > lower):
                lower = cut
            if slope < 0 and (upper is None or cut < upper):
                upper = cut
        if lower is not None and upper is not None and lower > upper:
            return None
    if lower is not None and lower == upper:
        if lower.denominator % prime == 0 or (lower.numerator - lower.denominator) % prime:
            return None
    # Every positive-length real interval contains rationals congruent to 1 mod p.
    return lower, upper


def audit_grid(heights, prime, bound, minima, resolution):
    n = len(heights)
    weights = score_row(heights, resolution, prime)
    counts = Counter(dot(weights, x) for x in minima)
    local, global_hits = set(), set()
    example = None
    for bit in range(n.bit_length() - 1):
        groups = bit_halves(n, bit)
        tables = [extremize(group, heights, weights, bound) for group in groups]
        corner_cache = {}
        for x in sorted(minima):
            score = dot(weights, x)
            if score == 0:
                continue
            pair = []
            for group, table in zip(groups, tables):
                key = sum(x[i] ** 2 for i in group), sum(x[i] * weights[i] for i in group)
                height = sum(x[i] * heights[i] for i in group)
                if height not in (table[key][0][0], table[key][1][0]):
                    break
                pair.append(height)
            if len(pair) != 2:
                continue  # A nonzero compatible t forces both component extrema.
            local.add(x)
            if score not in corner_cache:
                corner_cache[score] = corners_at(score, *tables, bound)
            for sign in (-1, 1):
                interval = support_interval(pair, corner_cache[score], sign, prime)
                if interval is not None:
                    global_hits.add(x)
                    if example is None and sign == 1 and sum(pair) == 0 and pair[1]:
                        example = (bit, score, x, pair, interval)
    isolated = sorted(s for s, count in counts.items() if s != 0 and count == 1)
    return len(local), len(global_hits), isolated, example


def main():
    n, prime, root = 64, 67073, 1266
    heights, winner, report = first_join(prime, root, n)
    bound, resolution, bit, left, right, attempts = report
    print(f"First join at B={bound}, R={resolution}, bit={bit}, after {attempts} pairs of tables")
    print(f"  halves (energy,score,height) {left} {right}")
    print(f"  word {[(i,z) for i,z in enumerate(winner) if z]}")

    minima, minimum = reference_minima(n, prime, root)
    assert winner in minima and minimum == norm(winner) and (bound, resolution, bit) == (4, 32, 4)
    print(f"Independent minimum {minimum}, {len(minima)} shortest words")
    for r, expected in ((8, (0, 0)), (32, (2, 0)), (128, (20, 0)), (512, (60, 4))):
        local, exposed, isolated, example = audit_grid(heights, prime, minimum, minima, r)
        assert (local, exposed) == expected
        print(f"R={r}: nonzero-score component hits={local}, compatible global extrema={exposed}, "
              f"isolating scores={isolated}")
        if r == 8:
            assert len(isolated) == 2
        if r == 512:
            bit, score, x, (a, c), interval = example
            assert (bit, score) == (1, -1) and dot(score_row(heights, r, prime), x) == score
            assert interval == (Fraction(1550, 1573), Fraction(4136, 4165))
            sample = 1 - Fraction(3 * prime, 1 << 24)
            assert interval[0] < sample < interval[1] < Fraction(-a, c) == 1
            assert sample.denominator % prime and (sample.numerator - sample.denominator) % prime == 0
            # Independent full-word DP at the interior sample and the orthogonality value.
            weights = score_row(heights, r, prime)
            for t, should_maximize in ((sample, True), (Fraction(1), False)):
                scaled = [h * (t.numerator if i >> bit & 1 else t.denominator)
                          for i, h in enumerate(heights)]
                table = extremize(range(n), scaled, weights, minimum)
                maximum = max(last[0] for (_, s), (_, last) in table.items() if s == score)
                assert (dot(scaled, x) == maximum) == should_maximize
            print(f"  bit={bit}, score={score}, maximum on [{interval[0]}, {interval[1]}], "
                  f"compatible interior t={sample}, orthogonality t=1")
    print("PASS")


if __name__ == "__main__":
    main()
