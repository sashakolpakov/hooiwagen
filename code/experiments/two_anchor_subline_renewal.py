"""Exact degree-64 replay of a two-anchor conductor-line search. Requires python-flint."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb

from flint import fmpq_poly, fmpz

N = 64
M = N // 2
Y = fmpq_poly([0, 1])
MODULUS = Y**M + 1
ONE = fmpq_poly([1])
AUX = 2013265921
ETA = pow(31, (AUX - 1) // (2 * M), AUX)
assert fmpz(AUX).is_prime() and pow(ETA, M, AUX) == AUX - 1


def signed_terms(size):
    signs = tuple(product((-1, 1), repeat=size))
    for sites in combinations(range(M), size):
        for values in signs:
            yield tuple(zip(sites, values))


def polynomial(terms):
    word = fmpq_poly()
    for site, value in terms:
        word[site] = value
    return word


def reading(terms, powers, modulus):
    return sum(value * powers[site] for site, value in terms) % modulus


def squared(word):
    return sum(c * c for c in word)


def determinant(v, w):
    return (v[0] * w[1] - v[1] * w[0]) % MODULUS


def rotate(w):
    return Y * w[1] % MODULUS, w[0]


def even_odd(f):
    return tuple(fmpq_poly([f[i] for i in range(j, len(f), 2)]) for j in (0, 1))


def embed(f):
    return fmpq_poly([f[i // 2] if i % 2 == 0 else 0 for i in range(2 * len(f))])


def cramer(a, b, c):
    return b[0] * c[1] - b[1] * c[0], a[0] * b[1] - a[1] * b[0]


def second_line(v, w):
    a = determinant(v, rotate(w))
    b = determinant(v, w)
    c = determinant(w, rotate(w))
    numerator, denominator = cramer(even_odd(a), even_odd(b), even_odd(c))
    numerator = embed(numerator) % MODULUS
    denominator = embed(denominator) % MODULUS
    if not denominator:
        return None
    return tuple((numerator * x + denominator * y) % MODULUS for x, y in zip(v, w))


def evaluate(poly, root):
    value = 0
    for coefficient in reversed(list(poly)):
        value = (root * value + int(coefficient)) % AUX
    return value


def modular_anchors(anchors, root):
    return [tuple(evaluate(q, root) for q in v) for v in anchors]


def modular_second(v, w, v_minus, w_minus):
    def det(u, z):
        return (u[0] * z[1] - u[1] * z[0]) % AUX

    w_rot = (ETA * w[1] % AUX, w[0])
    w_rot_minus = (-ETA * w_minus[1] % AUX, w_minus[0])
    a = det(v, w_rot), det(v_minus, w_rot_minus)
    b = det(v, w), det(v_minus, w_minus)
    c = det(w, w_rot), det(w_minus, w_rot_minus)
    num, den = cramer(a, b, c)
    point = tuple((num * x + den * y) % AUX for x, y in zip(v, w))
    return den % AUX, point


def prepare():
    powers = [pow(ETA, j, AUX) for j in range(M)]
    heavy = defaultdict(list)
    for size in range(1, 4):
        for terms in signed_terms(size):
            heavy[reading(terms, powers, AUX)].append(terms)
    assert sum(map(len, heavy.values())) == 41728
    lights = [(ONE, 1, 1)]
    for d in range(1, M // 2 + 1):
        for sign in (-1, 1):
            lights.append((1 + sign * Y**d, (1 + sign * powers[d]) % AUX, 2))
    return heavy, lights


def anchor_pool(prime, omega):
    powers = [pow(omega, 2 * j, prime) for j in range(M)]
    slots = {-omega * (1 - powers[d]) % prime: d for d in range(1, M // 2 + 1)}
    assert len(slots) == M // 2
    anchors = []
    pure = []
    for size in range(1, 4):
        for terms in signed_terms(size):
            if not reading(terms, powers, prime):
                pure.append(polynomial(terms))

    def collect(terms):
        value = reading(terms, powers, prime)
        if not value:
            pure.append(polynomial(terms))
        if value in slots:
            anchors.append((polynomial(terms), 1 - Y**slots[value]))

    for j in range(M):
        for coefficient in (-2, 2):
            collect(((j, coefficient),))
    for terms in signed_terms(4):
        collect(terms)
    return anchors, pure


def native(f, prime, omega):
    return int(f[0](omega**2) + omega * f[1](omega**2)) % prime == 0


def invert(a):
    gcd, inverse, _ = a.xgcd(MODULUS)
    assert gcd == 1
    return inverse % MODULUS


def price(point, build, prime, omega, heavy, lights, pure, stats):
    """Return normalized representatives of all successful nonzero orientations."""
    hits = set()
    line = None

    def actual():
        nonlocal line
        if line is None:
            line = build()
        return line

    def accept(word):
        if native(word, prime, omega) and not determinant(actual(), word):
            assert 0 < sum(squared(q) for q in word) <= 4
            hits.add(tuple(tuple(int(c) for c in q) for q in word))

    for orientation in (0, 1):
        left, right = point[orientation], point[1 - orientation]
        def orient(lo, hi, orientation=orientation):
            return (hi, lo) if orientation else (lo, hi)

        if right == 0 and pure and not actual()[1 - orientation]:
            for q in pure:
                accept(orient(q, fmpq_poly()))
        if left:
            slope = right * pow(left, -1, AUX) % AUX
            for light, key, energy in lights:
                stats["queries"] += 1
                for terms in heavy.get(key * slope % AUX, ()):
                    if len(terms) + energy <= 4:
                        stats["shortlist"] += 1
                        accept(orient(light, polynomial(terms)))
        elif not right and actual()[orientation]:
            # Bad auxiliary reduction. The exact ratio has degree less than M.
            ratio = actual()[1 - orientation] * invert(actual()[orientation]) % MODULUS
            for light, _, energy in lights:
                stats["exact_ratios"] += 1
                other = light * ratio % MODULUS
                if other.denom() == 1 and 0 < squared(other) <= 4 - energy:
                    accept(orient(light, other))
        # For left=0 mod AUX, right nonzero, every tested light is a unit at ETA.
    return hits


def independent_counts(prime, omega):
    """Normalize one signed unit at index zero; split off the two largest sites."""
    powers = [pow(omega, j, prime) for j in range(N)]
    partial = [int(1 % prime == 0)] + [0] * 4
    singles, pairs = Counter(), Counter()
    for j in range(1, N):
        for sign in (-1, 1):
            v = sign * powers[j]
            key = (-1 - v) % prime
            partial[1] += int(key == 0)
            partial[2] += singles[key]
            partial[3] += pairs[key]
            for k in range(j + 1, N):
                partial[4] += pairs[(key - powers[k]) % prime]
                partial[4] += pairs[(key + powers[k]) % prime]
        for key, count in singles.items():
            pairs[(key + powers[j]) % prime] += count
            pairs[(key - powers[j]) % prime] += count
        singles[powers[j]] += 1
        singles[-powers[j] % prime] += 1
    counts = []
    for e, normalized in enumerate(partial, 1):
        value, remainder = divmod(2 * N * normalized, e)
        assert not remainder
        counts.append(value)
    counts[4] += 2 * N * sum((2 + s * v) % prime == 0
                              for v in powers[1:] for s in (-1, 1))
    return counts


def run(prime, omega, heavy, lights):
    anchors, pure = anchor_pool(prime, omega)
    values = modular_anchors(anchors, ETA)
    partners = modular_anchors(anchors, -ETA)
    singles, pairs = [], []
    stats = Counter()
    for i, (v, point) in enumerate(zip(anchors, values)):
        words = price(point, lambda v=v: v, prime, omega, heavy, lights, pure, stats)
        if words:
            singles.append((i, words))
    if not singles:
        for i, v in enumerate(anchors):
            for j, w in enumerate(anchors):
                if i == j:
                    stats["singular"] += 1
                    continue
                den, point = modular_second(values[i], values[j], partners[i], partners[j])
                if not den and second_line(v, w) is None:
                    stats["singular"] += 1
                    continue
                stats["pairs"] += 1
                words = price(point, lambda v=v, w=w: second_line(v, w), prime, omega,
                              heavy, lights, pure, stats)
                if words:
                    pairs.append((i, j, words))
    counts = independent_counts(prime, omega)
    minimum = next(i for i, count in enumerate(counts, 1) if count)
    result = (len(anchors), len(singles), stats["pairs"], len(pairs), counts[3], minimum)
    if pairs:
        assert prime == 70913 and [row[:2] for row in pairs] == [(107, 122), (122, 107)]
        b = Y**4 - Y**10 - Y**16
        word = tuple(tuple(int(c) for c in q) for q in (ONE, b))
        assert all(word in words for _, _, words in pairs)
    print(prime, omega, *result, stats["queries"], stats["shortlist"],
          stats["exact_ratios"], flush=True)
    return result


def main():
    heavy, lights = prepare()
    # The second panel was specified after examining the first and before running it.
    expected = [
        (123, 2, 0, 0, 128, 4), (146, 0, 21166, 0, 0, 5),
        (120, 0, 14280, 0, 0, 5), (120, 2, 0, 0, 128, 4),
        (129, 0, 16510, 0, 0, 5), (127, 0, 16002, 2, 128, 4),
        (125, 1, 0, 0, 128, 4), (139, 0, 19174, 0, 0, 5),
        (111, 1, 0, 0, 128, 4), (128, 0, 16256, 0, 0, 5),
        (128, 0, 16256, 0, 0, 5), (116, 1, 0, 0, 128, 4),
        (118, 2, 0, 0, 128, 4), (123, 1, 0, 0, 128, 4),
        (98, 1, 0, 0, 128, 4), (130, 1, 0, 0, 128, 4),
    ]
    print("p omega anchors single_hits pair_lines pair_hits shell4 minimum "
          "heavy_key_lookups heavy_records exact_ratio_tests")
    assert 2 * M + 16 * comb(M, 4) == 575424
    prime = 67073
    for expected_row in expected:
        prime += 128
        while not fmpz(prime).is_prime():
            prime += 128
        omega = next(i for i in range(2, prime) if pow(i, N, prime) == prime - 1)
        assert run(prime, omega, heavy, lights) == expected_row


if __name__ == "__main__":
    main()
