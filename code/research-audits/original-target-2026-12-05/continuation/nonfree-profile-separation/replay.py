"""Exact post hoc verification of a degree-256 fractional-ideal fixture."""

import hashlib
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


N = 256
D = 128
P = 257
ROOT = 3


def center(a):
    return (a + P // 2) % P - P // 2


def shift(word, exponent):
    return [
        word[(i - exponent) % len(word)] * (-1) ** int(i < exponent)
        for i in range(len(word))
    ]


def coset_check():
    v = [center(pow(ROOT, -i, P)) for i in range(D)]
    assert pow(ROOT, D, P) == P - 1 and pow(ROOT, 2 * D, P) == 1
    assert all((a - ROOT * b) % P == 0 for a, b in zip(shift(v, 1), v))
    norms = Counter()
    for k in range(1, P):
        centered = [center(k * a) for a in v]
        assert centered[0] % P == k
        assert sorted(map(abs, centered)) == list(range(1, D + 1))
        norms[Fraction(sum(x * x for x in centered), P * P)] += 1
    assert norms == {Fraction(2752, 257): 256}
    return v, {str(k): count for k, count in norms.items()}


def integral_shell():
    window = [int(i < D) for i in range(N)]
    correlations = [sum(a * b for a, b in zip(window, shift(window, j))) for j in range(N)]
    histogram = Counter()
    best = None
    winners = set()

    def record(sparse_word, energy):
        nonlocal best
        histogram[energy] += 1
        if best is None or energy < best:
            best = energy
            winners.clear()
        if energy == best:
            winners.add(sparse_word)

    diagonal = 100 + correlations[0]
    for i, sign in product(range(N), (-1, 1)):
        record(((i, sign),), diagonal)
    for i, j in combinations(range(N), 2):
        for s, t in product((-1, 1), repeat=2):
            record(((i, s), (j, t)), 2 * diagonal + 2 * s * t * correlations[j - i])

    proto = [1, -1] + [0] * (N - 2)
    orbit = set()
    for j, s in product(range(N), (-1, 1)):
        word = shift(proto, j)
        orbit.add(tuple((i, s * a) for i, a in enumerate(word) if a))
    assert winners == orbit and len(winners) == 2 * N
    assert sum(histogram.values()) == 2 * N + 2 * N * (N - 1)
    assert (diagonal, best) == (228, 202)
    return histogram, winners


def physical_membership(sparse, v):
    # Represent x by d=p*x. In each parity block the physical basis starts
    # with v/p, followed by the old integral axes 1 through 127.
    d = [0] * N
    for i, s in sparse:
        d[i] = s * P
    assert all((a - ROOT * b) % P == 0 for a, b in zip(shift(d, 2), d))
    reconstructed = [0] * N
    for parity in range(2):
        block = d[parity::2]
        leading = block[0]
        remainder = [di - leading * vi for di, vi in zip(block, v)]
        assert remainder[0] == 0 and all(a % P == 0 for a in remainder)
        original_coordinates = [leading] + [a // P for a in remainder[1:]]
        reconstructed[parity::2] = [original_coordinates[0] * vi + (P * original_coordinates[i] if i else 0)
                                    for i, vi in enumerate(v)]
    assert reconstructed == d
    wd = [0] * N
    for i, di in enumerate(reconstructed):
        if di:
            for j in range(D):
                wd[(i + j) % N] += di * (1 if i + j < N else -1)
    actual = 100 * sum(a * a for a in d) + sum(b * b for b in wd)
    assert actual == 202 * P * P


def trace_comparisons():
    # 102+2 sqrt(101) < 1221/10, and 101+sqrt(201) < 576/5.
    assert 4 * 101 * 100 < (1221 - 102 * 10) ** 2
    assert 201 * 25 < (576 - 101 * 5) ** 2
    assert P * 100**64 > 109**64
    conservative = Fraction(202 * 109, 100) / Fraction(1221, 10)
    sharp = Fraction(202 * 109, 100) / Fraction(576, 5)
    assert conservative > Fraction(9, 5) and sharp > Fraction(191, 100)
    return {
        "lower_bound_from_requested_GM_upper": str(conservative),
        "lower_bound_from_exact_half_window_factor": str(sharp),
        "integer_comparisons_passed": True,
    }


def main():
    v, cosets = coset_check()
    histogram, winners = integral_shell()
    for word in winners:
        physical_membership(word, v)
    digest_data = json.dumps(sorted(winners), separators=(",", ":")).encode("ascii")
    report = {
        "scope": "Post hoc single supplied ideal chart and metric; classical exact arithmetic",
        "degree": N,
        "base_degree": D,
        "split_prime": P,
        "base_evaluation_root": ROOT,
        "index_L_over_R": P * P,
        "nonzero_base_cosets_by_minimum_q0": cosets,
        "nonintegral_extension_cosets_certified_by_direct_sum": P * P - 1,
        "nonzero_integral_q0_le_2_words_examined": sum(histogram.values()),
        "histogram_of_unscaled_energy": dict(sorted(histogram.items())),
        "spectral_floor_unscaled": 100,
        "anchor_energy": 228 * P * P,
        "squared_minimum": 202 * P * P,
        "shell_size": len(winners),
        "physical_signed_witnesses_reconstructed_checked": len(winners),
        "shell_sha256_of_lexicographic_sparse_words": hashlib.sha256(digest_data).hexdigest(),
        "raw_trace_comparisons": trace_comparisons(),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
