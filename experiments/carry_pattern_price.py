"""Exact two-pattern native-word pricing, with no scale or support supplied.

Run: python3 experiments/carry_pattern_price.py

For each disjoint pair of nonzero ternary patterns H1,H2 of support <= u,
solve the *integer* coefficient problem r*H1(row)+s*H2(row)=0 mod p.
Disjoint support makes the physical metric diag(|H1|,|H2|). Weighted
two-dimensional Gauss reduction finds its least NONZERO word in polynomial
bit time; coefficients, scales and digit schedules are not enumerated.

The result is exact over this union of lines and planes. It is an original
global minimum only with a separate coverage argument or reference check.
All arithmetic in the search uses Python integers, including comparisons.
There are sum_{j<=u} binom(n,j)*2^(j-1) patterns; the search takes
n^O(u) times polynomial written-bit work, with no numerical-p loop.
"""

from dataclasses import dataclass, asdict
from itertools import combinations, product
from math import gcd, isqrt
from time import perf_counter
import hashlib
import json
from pathlib import Path


@dataclass
class GaussStats:
    calls: int = 0
    iterations: int = 0
    max_iterations: int = 0
    max_coordinate_bits: int = 0
    max_gram_bits: int = 0


def weighted_dot(x, y, weights, stats):
    result = sum(w * a * b for w, a, b in zip(weights, x, y))
    stats.max_gram_bits = max(stats.max_gram_bits, abs(result).bit_length())
    return result


def gauss_price(r1, r2, p, weights, stats=None):
    """Return shortest nonzero (r,s) in the full congruence lattice.

    Prime p is an input assumption. Zero residues are allowed. A rank-two
    basis is always kept, so the forbidden zero coefficient pair is never
    a candidate. The returned reduced basis is also an exact SVP certificate.
    """
    if stats is None:
        stats = GaussStats()
    assert p >= 3 and p % 2 and all(w > 0 for w in weights)
    r1, r2 = r1 % p, r2 % p
    if r1:
        first, second = (p, 0), (-r2 * pow(r1, -1, p) % p, 1)
    elif r2:
        first, second = (1, 0), (0, p)
    else:
        first, second = (1, 0), (0, 1)
    index = p if r1 or r2 else 1
    stats.calls += 1
    iterations = 0
    while True:
        iterations += 1
        stats.max_coordinate_bits = max(
            stats.max_coordinate_bits,
            *(abs(a).bit_length() for a in first + second))
        q1 = weighted_dot(first, first, weights, stats)
        q2 = weighted_dot(second, second, weights, stats)
        if q2 < q1:
            first, second, q1, q2 = second, first, q2, q1
        inner = weighted_dot(first, second, weights, stats)
        # Exact nearest integer; a half tie goes towards positive infinity.
        multiplier = (2 * inner + q1) // (2 * q1)
        if multiplier == 0:
            break
        second = tuple(b - multiplier * a for a, b in zip(first, second))
    stats.iterations += iterations
    stats.max_iterations = max(stats.max_iterations, iterations)
    assert any(first)
    assert (r1 * first[0] + r2 * first[1]) % p == 0
    assert abs(first[0] * second[1] - first[1] * second[0]) == index
    assert q1 <= q2 and 2 * abs(inner) <= q1
    return first, q1


@dataclass(frozen=True)
class Pattern:
    sites: tuple
    signs: tuple
    mask: int
    residue: int

    @property
    def size(self):
        return len(self.sites)


def ternary_patterns(row, p, u):
    """One representative modulo overall sign, absorbed in integer r,s."""
    for size in range(1, min(len(row), u) + 1):
        for sites in combinations(range(len(row)), size):
            for tail in product((-1, 1), repeat=size - 1):
                signs = (1,) + tail
                yield Pattern(sites, signs, sum(1 << i for i in sites),
                              sum(row[i] * s for i, s in zip(sites, signs)) % p)


def combine(n, first, r, second=None, s=0):
    result = [0] * n
    for i, sign in zip(first.sites, first.signs):
        result[i] += r * sign
    if second is not None:
        for i, sign in zip(second.sites, second.signs):
            result[i] += s * sign
    return tuple(result)


def energy(x):
    return sum(a * a for a in x)


def search(row, p, u):
    """Complete restricted-class search; no incumbent, target or gauge given."""
    if not row or u < 1:
        raise ValueError("need a nonempty row and u >= 1")
    if p < 3 or p % 2 == 0:
        raise ValueError("p must be an odd prime")
    row = tuple(a % p for a in row)
    patterns = list(ternary_patterns(row, p, u))
    stats, pair_count, zero_patterns = GaussStats(), 0, 0
    best = descriptor = None
    # Include every one-pattern line, even when n=1 gives no disjoint pair.
    for h in patterns:
        coefficient = 1 if h.residue == 0 else p
        zero_patterns += h.residue == 0
        candidate = combine(len(row), h, coefficient)
        if best is None or energy(candidate) < energy(best):
            best = candidate
            descriptor = (h, coefficient, None, 0)
    for first, second in combinations(patterns, 2):
        if first.mask & second.mask:
            continue
        pair_count += 1
        (r, s), cost = gauss_price(
            first.residue, second.residue, p, (first.size, second.size), stats)
        candidate = combine(len(row), first, r, second, s)
        assert any(candidate) and energy(candidate) == cost
        assert sum(a * b for a, b in zip(row, candidate)) % p == 0
        if cost < energy(best):
            best = candidate
            descriptor = first, r, second, s
    assert best is not None and any(best)
    assert sum(a * b for a, b in zip(row, best)) % p == 0
    first, r, second, s = descriptor
    return best, {
        "patterns": len(patterns), "disjoint_pairs": pair_count,
        "zero_residue_patterns": zero_patterns,
        "first_pattern": {"sites": first.sites, "signs": first.signs},
        "second_pattern": None if second is None else
        {"sites": second.sites, "signs": second.signs},
        "coefficients": (r, s), "gauss": asdict(stats),
    }


def ball(n, cap):
    """Independent ambient enumeration, not a union of pattern planes."""
    def visit(prefix, remaining):
        if len(prefix) == n:
            yield prefix
            return
        for value in range(-isqrt(remaining), isqrt(remaining) + 1):
            yield from visit(prefix + (value,), remaining - value * value)
    yield from visit((), cap)


def reference_minimum(row, p, cap):
    best, count = None, 0
    for x in ball(len(row), cap):
        count += 1
        if any(x) and sum(a * b for a, b in zip(row, x)) % p == 0:
            if best is None or energy(x) < energy(best):
                best = x
    return best, count


def audit_gauss():
    """Separate bounded coefficient enumeration, including all zero cases."""
    count = 0
    for p in (3, 5, 7, 11):
        for r1, r2 in product(range(p), repeat=2):
            for weights in ((1, 1), (1, 2), (2, 3), (3, 1), (17, 1)):
                (r, s), got = gauss_price(r1, r2, p, weights)
                candidates = [weights[0] * a * a + weights[1] * b * b
                              for a in range(-isqrt(got // weights[0]),
                                             isqrt(got // weights[0]) + 1)
                              for b in range(-isqrt(got // weights[1]),
                                             isqrt(got // weights[1]) + 1)
                              if (a or b) and (r1 * a + r2 * b) % p == 0]
                assert got == min(candidates)
                assert weights[0] * r * r + weights[1] * s * s == got
                count += 1
    return count


def native_row(n, p, omega):
    assert n & (n - 1) == 0 and pow(omega, n, p) == p - 1
    return tuple(pow(omega, i, p) for i in range(n))


def fixture(name, row, p, u, reference_cap=None):
    word, work = search(row, p, u)
    report = {"name": name, "p": p, "row": row, "u": u, "word": word,
              "energy": energy(word), "support": sum(a != 0 for a in word), **work}
    if reference_cap is not None:
        # The reference is called AFTER the complete input-only pattern search.
        reference, count = reference_minimum(row, p, reference_cap)
        assert reference is not None
        report["reference_ball_words"] = count
        report["independent_global_minimum"] = energy(reference)
        report["independently_global"] = energy(word) == energy(reference)
    else:
        report["independently_global"] = None
        report["scope"] = "Exact restricted-class optimum; no global-minimum claim."
    return report


def main():
    started = perf_counter()
    checks = audit_gauss()
    reports = [
        fixture("odd_modulus_wrap", (2, 3), 7, 1, 5),
        fixture("zero_residue_pattern", (1, 6, 2), 7, 2, 2),
        fixture("native_n8_two_magnitudes", native_row(8, 641, 16), 641, 3, 7),
        fixture("native_n8_restricted_miss", native_row(8, 97, 8), 97, 1, 4),
    ]
    assert reports[0]["energy"] == 5
    assert sum(a * b for a, b in zip((2, 3), reports[0]["word"])) != 0
    assert reports[1]["zero_residue_patterns"] > 0 and reports[1]["energy"] == 2
    native = reports[2]
    assert native["independently_global"] and native["support"] > native["u"]
    assert len({abs(a) for a in native["word"] if a}) == 2
    assert not reports[3]["independently_global"]
    # Exact Lucas primality certificate for a large genuine native field.
    p = 18446744069414584321
    factors = (2, 3, 5, 17, 257, 65537)
    assert p - 1 == 2 ** 32 * 3 * 5 * 17 * 257 * 65537
    assert all(all(q % d for d in range(2, isqrt(q) + 1)) for q in factors)
    assert pow(7, p - 1, p) == 1
    assert all(gcd(pow(7, (p - 1) // q, p) - 1, p) == 1 for q in factors)
    large = fixture("native_64bit_modulus", native_row(4, p, pow(7, (p - 1) // 8, p)),
                    p, 1)
    assert large["gauss"]["max_gram_bits"] > 100
    reports.append(large)
    print(json.dumps({
        "status": "PASS", "independent_gauss_comparisons": checks, "cases": reports,
        "scope": "Two-pattern class only. Global equality is separately checked on "
                 "the stated tiny balls; the restricted-miss case demonstrates the limitation.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "elapsed_seconds": round(perf_counter() - started, 3),
    }, indent=2))


if __name__ == "__main__":
    main()
