"""Price native recurrence languages with the signed boundary and the true energy."""

from collections import defaultdict
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpq_poly, fmpz
from folded_anchor_windows import energy, evaluate
from gaussian_rejected_orbits import RotationCounts


def primitive(vec):
    divisor = gcd(*vec)
    if not divisor:
        return tuple(vec)
    if next(c for c in vec if c) < 0:
        divisor = -divisor
    return tuple(c // divisor for c in vec)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def small_blind():
    """All low-alphabet local spans, before the original modulus is tested."""
    n, p, omega, cap = 4, 17, 2, 5
    tuples = tuple(product(range(-2, 3), range(-1, 2), range(-1, 2)))
    lines = {primitive(v) for v in tuples if any(v)}
    normals = {primitive(cross(a, b)) for a, b in combinations(lines, 2)}
    normals.discard((0, 0, 0))
    languages = {frozenset({(0, 0, 0)})}
    languages.update(frozenset(v for v in tuples if not any(cross(v, a))) for a in lines)
    languages.update(frozenset(v for v in tuples if sum(x * y for x, y in zip(v, a)) == 0)
                     for a in normals)
    reported = set()
    for language in languages:
        edges = defaultdict(list)
        for x, previous, new in sorted(language):
            edges[previous].append((new, x))
        trial = None
        for start in (-1, 0, 1):
            paths = {start: (0, ())}
            for j in range(n):
                following = {}
                for previous, (score, word) in paths.items():
                    for new, x in edges[previous]:
                        candidate = (score + x * x, (*word, x))
                        if (j == 0 and x <= 0) or candidate[0] > cap:
                            continue
                        prior = following.get(new)
                        if prior is None or candidate < prior:
                            following[new] = candidate
                paths = following
            result = paths.get(-start)
            if result is not None and (trial is None or result < trial):
                trial = result
        if trial is not None and not evaluate(trial[1], omega, p):
            reported.add(trial)
    assert reported and min(reported)[0] == 5
    print("blind n=4 languages", len(languages), "verified least energy", min(reported)[0])


def native_inverse(n, p, omega, coefficients, top):
    modulus = fmpq_poly([1] + [0] * (n - 1) + [1])
    denominator = fmpq_poly(list(coefficients))
    one, inverse, _ = denominator.xgcd(modulus)
    if one.degree() != 0:
        return None
    multiplier = fmpq_poly(list(top)) * inverse / one[0] % modulus
    if int(multiplier.denom()) != p:
        return None
    numerator = tuple(int(multiplier.numer()[j]) for j in range(n))
    shifted = (-numerator[-1], *numerator[:-1])
    if any((a - omega * b) % p for a, b in zip(shifted, numerator)):
        return None
    assert any(t % p for t in numerator)
    one, inverse, _ = fmpq_poly(list(top)).xgcd(modulus)
    physical_from_carries = denominator * inverse / one[0] % modulus
    return numerator, sum(bool(c) for c in physical_from_carries), int(physical_from_carries.denom())


def cyclic_minimum(n, coefficients, cap, carry_cap, top):
    physical_cap = isqrt(cap)
    carry_range = range(-carry_cap, carry_cap + 1)
    initials = list(product(carry_range, carry_range, range(1, physical_cap + 1)))
    best = cap
    best_word = None
    transitions = 0
    for start in initials:
        end = tuple(-v for v in start)
        paths = {start: (0, ())}
        for i in range(n):
            following = {}
            for (a, b, previous), (score, prefix) in paths.items():
                choices = carry_range if i < n - 2 else (end[i - (n - 2)],)
                for k in choices:
                    value = coefficients[0] * k + coefficients[1] * b + coefficients[2] * a - top[1] * previous
                    if value % top[0]:
                        continue
                    x = value // top[0]
                    new_score = score + x * x
                    if new_score > best:
                        continue
                    transitions += 1
                    state = (b, k, x)
                    if state not in following or new_score < following[state][0]:
                        following[state] = (new_score, (*prefix, x))
            paths = following
        if end in paths:
            best, best_word = paths[end]
    return best, best_word, len(initials), transitions


def native_fixture(n, p, omega, expected, radius=3, tops=((1, -1),)):
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    checked = 0
    attempts = 0
    for d0, d1, d2 in product(range(-radius, radius + 1), range(-radius, radius + 1), range(1, radius + 1)):
        coefficients = (d0, d1, d2)
        checked += 1
        if evaluate(coefficients, omega, p):
            continue
        attempts += 1
        candidates = [(u, native_inverse(n, p, omega, coefficients, u)) for u in tops]
        usable = [(u, cert) for u, cert in candidates if cert is not None]
        assert len(usable) == 1
        top, (numerator, dense_terms, physical_denominator) = usable[0]
        cap = energy(coefficients)
        carry_cap = isqrt(cap * energy(numerator)) // p
        best, word, starts, steps = cyclic_minimum(n, coefficients, cap, carry_cap, top)
        assert word and energy(word) == best == expected and not evaluate(word, omega, p)
        counts = RotationCounts(n, p, omega, 31, 1, best)
        assert len(counts.legal[best]) < 31
        assert all((p * k % 31) in counts.legal[best] for k in (-1, 0, 1))
        raw = counts.suffix[0][best]
        frequencies = tuple(raw[(p * k % 31,)] for k in (0, 1, -1))
        assert best > 4 and min(frequencies) > 2000
        print("n,p,root", (n, p, omega), "denominator", coefficients,
              "cap,carry cap", (cap, carry_cap), "inverse support and denominator", (dense_terms, physical_denominator),
              "initial states", starts, "live transitions", steps, "minimum", best,
              "word", tuple((j, x) for j, x in enumerate(word) if x),
              "unrepresented raw buckets at 0,1,-1", frequencies)
    assert checked == radius * (2 * radius + 1) ** 2 and attempts == 1


if __name__ == "__main__":
    small_blind()
    native_fixture(16, 32993, 28383, 6)
    native_fixture(16, 19894753, 14788923, 14)
    native_fixture(32, 924761467196417, 763310667275570, 14)
    native_fixture(8, 22961, 16871, 17, radius=5, tops=((1, -1), (-3, 1)))
