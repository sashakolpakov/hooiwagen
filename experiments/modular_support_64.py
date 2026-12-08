"""Check all 256 archived minima, in three archived bases. Run at the repo root."""
import json
from collections import Counter
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz_mat as Mat


def gcd_closure(word, cutoff):
    candidates = set()
    for value in {abs(x) for x in word if abs(x) >= cutoff}:
        added = {gcd(value, old) for old in candidates}
        candidates.update(g for g in added if g >= cutoff)
        candidates.add(value)
    return candidates


def support(word, cutoff, moduli):
    # If no nonzero entry is divisible, the cost equals the literal support.
    best = sum(bool(x) for x in word)
    for m in moduli:
        if m >= cutoff:
            best = min(best, sum(bool(x % m) for x in word))
    return best


def explicit_divisors(value, cache):
    if value not in cache:
        result = set()
        for d in range(1, isqrt(value) + 1):
            if value % d == 0:
                result.update((d, value // d))
        cache[value] = result
    return cache[value]


def main():
    root = Path("research-audits/dyadic-single-row")
    fixture = root / "no-descent-64"
    gram = Mat(json.loads((fixture / "input.json").read_text())["G"])
    certificate = json.loads((fixture / "verification-only.json").read_text())
    words = certificate["signed_minima_original_written_coordinates"]
    assert len(set(map(tuple, words))) == 256
    original = Mat(words).transpose()
    costs = original.transpose() * gram * original
    assert all(costs[i, i] == 4 for i in range(256))
    earlier = json.loads((root / "affine-orbit-diagnostic/all-columns64/results.json").read_text())
    stronger = json.loads((fixture / "lll99-baseline/worker-result.json").read_text())
    bases = {"written": Mat([[int(i == j) for j in range(64)] for i in range(64)]),
             "LLL 3/4": Mat(earlier["ambient_gram_lll_columns"]).transpose(),
             "LLL 99/100": Mat(stronger["U"])}
    assert bases["LLL 99/100"].transpose() * gram * bases["LLL 99/100"] == Mat(stronger["reduced_gram"])
    cache = {}
    for name, basis in bases.items():
        assert abs(basis.det()) == 1
        coordinates = Mat([[int(x) for x in row] for row in basis.solve(original).tolist()])
        assert basis * coordinates == original
        counts = Counter()
        improved = 0
        for row in coordinates.transpose().tolist():
            w = tuple(map(int, row))
            best = support(w, 32, gcd_closure(w, 32))
            divisors = set()
            for x in set(map(abs, w)):
                if x >= 32:
                    divisors.update(explicit_divisors(x, cache))
            assert best == support(w, 32, divisors)
            counts[best] += 1
            improved += best < sum(bool(x) for x in w)
        print(name, "best support", min(counts), "signed ties", counts[min(counts)],
              "words improved by modular reduction", improved)


if __name__ == "__main__":
    main()
