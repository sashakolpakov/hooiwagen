"""Extract a short native difference from padded affine enumeration prefixes."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt

from affine_carry_geometry import centered_integers, rational_interval
from congruence_dither_anchors import dot, energy, native_rows
from modular_light_bridge import ModularKernel


def score_count(row_square, padded_cap, residue, modulus, prime):
    radius = isqrt(int(row_square * padded_cap))
    raw = (radius - residue) // modulus - (-radius - 1 - residue) // modulus
    return min(raw, prime // gcd(prime, modulus))


def padded_cut(kernel, residue, budget, target_cap, prime, node_cap):
    """On affordable completion depths, compare padded words at the original prime."""
    if residue % kernel.divisor:
        return None, Counter()
    basis, squares = kernel.basis, kernel.norms
    origin = tuple(a * (residue // kernel.divisor) for a in kernel.lift)
    for row, bstar, square in reversed(
        list(zip(basis, kernel.gs, squares, strict=True))
    ):
        amount = round(-dot(origin, bstar) / square)
        origin = tuple(a + amount * b for a, b in zip(origin, row, strict=True))
    starts = [
        dot(origin, orth) / square
        for orth, square in zip(kernel.gs, squares, strict=True)
    ]
    dimensions = len(basis)
    coordinates = [0] * dimensions
    row_square = energy(kernel.row)
    levels = []
    unassigned_square = 0
    for d in range(dimensions + 1):
        if d:
            unassigned_square += squares[d - 1]
        padded_cap = budget + unassigned_square / 4
        levels.append(
            score_count(row_square, padded_cap, residue, kernel.modulus, prime)
            if 2 * padded_cap <= target_cap
            else None
        )
    records = [defaultdict(list) for _ in levels]
    stats = Counter(nodes=0)

    def center(i, coefficients):
        return -starts[i] - sum(
            kernel.mu[j][i] * coefficients[j] for j in range(i + 1, dimensions)
        )

    def visit(d, remaining):
        if stats["nodes"] >= node_cap:
            return None
        stats["nodes"] += 1
        if levels[d] is not None:
            completion = coordinates.copy()
            for i in reversed(range(d)):
                completion[i] = round(center(i, completion))
            word = tuple(
                a + dot(completion, column)
                for a, column in zip(origin, zip(*basis), strict=True)
            )
            assert 2 * energy(word) <= target_cap
            assert dot(kernel.row, word) % kernel.modulus == residue
            key = dot(kernel.row, word) % prime
            bucket = records[d][key]
            stats["padded_nodes"] += 1
            for old in bucket:
                value = tuple(a - b for a, b in zip(word, old, strict=True))
                if 0 < energy(value) <= target_cap:
                    stats["collision_unassigned"] = d
                    stats["score_classes"] = levels[d]
                    return value
            bucket.append(word)
            assert len(bucket) <= dimensions + 1
            assert len(records[d]) <= levels[d]
        if not d:
            stats["exact_leaves"] += 1
            return None
        i = d - 1
        middle = center(i, coordinates)
        lo, hi = rational_interval(middle, remaining / squares[i])
        for z in centered_integers(lo, hi, middle.numerator, middle.denominator):
            coordinates[i] = z
            word = visit(i, remaining - squares[i] * (z - middle) ** 2)
            if word is not None:
                return word
            if stats["nodes"] >= node_cap:
                break
        return None

    return visit(dimensions, Fraction(budget)), stats


def native_replay():
    n = 4
    charged = Counter()
    for p in (17, 41, 73, 89, 97, 113, 137, 193, 233, 241, 257):
        omega = next(x for x in range(2, p) if pow(x, n, p) == p - 1)
        powers = [pow(omega, i, p) for i in range(n)]
        row = [(a + p // 2) % p - p // 2 for a in powers]
        upper = min(map(energy, native_rows(p, powers)))
        kernel = ModularKernel(row, p)
        for target_cap in (upper, upper + 1, upper + 2):
            for budget in range(1, target_cap // 2 + 1):
                for residue in range(1, p):
                    word, stats = padded_cut(
                        kernel, residue, budget, target_cap, p, 100
                    )
                    charged["coset_trials"] += 1
                    for field in ("nodes", "padded_nodes", "exact_leaves"):
                        charged[field] += stats[field]
                    if word is not None and stats["collision_unassigned"]:
                        assert (
                            0 < energy(word) <= target_cap
                            and dot(powers, word) % p == 0
                        )
                        print(
                            f"p={p} omega={omega} lll_upper={upper} budget={budget} short_cap={target_cap} residue={residue}"
                        )
                        print(
                            f"  projection_cut={dict(stats)} word={word} energy={energy(word)}"
                        )
                        print(f"  paid_trials={dict(charged)}")
                        return
    raise AssertionError("native projection control did not find an interior collision")


if __name__ == "__main__":
    native_replay()
