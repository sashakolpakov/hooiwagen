"""Certify the absence of small critical-band dual words of coefficient norm <= 6.

Run python3 experiments/acoustic_sparse_sums.py with python-flint installed.
Arb certifies each rounded root coordinate. The remaining search uses integers.
"""

from collections import defaultdict
from itertools import combinations, product
from math import comb, isqrt

from flint import arb, ctx


def rounded(value):
    nearest = (value + arb(1) / 2).floor().unique_fmpz()
    if nearest is None:
        raise ArithmeticError("Root interval straddled a rounding boundary")
    return int(nearest)


def check_witness(n):
    # One fixed real Laurent word, written as sum a_j (X^j+X^(-j)).
    # The first was located by a sum search, the second by lattice reduction.
    chosen = {
        64: {8: -1, 13: 1, 20: -1, 25: 1, 26: 1, 31: 1},
        128: {3: -1, 9: 1, 11: 1, 13: -1, 21: 1, 28: -1, 29: -1,
              39: -1, 40: 1, 44: 1, 51: 1, 57: -1, 62: 2, 63: -1},
    }
    coeff = chosen[n]
    ctx.prec = 3 * n + 80
    b = 1 << n
    half_a = (b * (arb(1) / n).cos_pi()).ceil().unique_fmpz()
    if half_a is None:
        raise ArithmeticError("Insufficient precision for the critical diagonal")
    a = 2 * int(half_a) + 1
    raw, log_det_ratio = arb(0), arb(0)
    for k in range(1, 2 * n, 2):
        cosine = (arb(k) / n).cos_pi()
        symbol = a - 2 * b * cosine
        value = sum(2 * c * (arb(k * j) / n).cos_pi() for j, c in coeff.items())
        raw += b * 2 * (1 - cosine) * value**2 / (n * symbol)
        log_det_ratio += (symbol / b).log() / n
    normalized = raw * log_det_ratio.exp()
    raw_floor = int((10**6 * raw).floor().unique_fmpz())
    normalized_floor = int((10**6 * normalized).floor().unique_fmpz())
    assert (raw_floor, normalized_floor) == {
        64: (13987570, 4405308), 128: (34065005, 9757747)}[n]
    print(f"n={n} supplied witness coefficient norm={2*sum(c*c for c in coeff.values())} "
          f"floor(1e6*raw)={raw_floor} floor(1e6*normalized)={normalized_floor}")


def check(n):
    scale = 1 << (n // 2 + 15)
    ctx.prec = 2 * scale.bit_length() + 40
    points = [(rounded(scale * (arb(j) / n).cos_pi()),
               rounded(scale * (arb(j) / n).sin_pi())) for j in range(n)]
    # B/H1 = B*lambda_1/delta. A normalized raw dual value <=7 requires
    # |f(zeta)|^2 <= 21 n^3/(8 B), since delta<3 and lambda_1>=4/n^2.
    numerator, denominator = 21 * n**3, 8 * 2**n
    assert 9 * n**4 * numerator < denominator  # exclusions for <=4 summands
    width = isqrt(scale**2 * numerator // denominator) + 4
    side = width + 1
    neighbors = tuple(product((-1, 0, 1), repeat=2))
    signs = (1, -1)
    # Rotate an occupied signed site to +1 at position zero. Retain all signed
    # pairs elsewhere, inserting each in its own bin and the eight neighbors.
    bins = defaultdict(list)
    for i, j in combinations(range(1, n), 2):
        for a, b in product(signs, repeat=2):
            x = a * points[i][0] + b * points[j][0]
            y = a * points[i][1] + b * points[j][1]
            cx, cy = x // side, y // side
            mask = (1 << i) | (1 << j)
            for dx, dy in neighbors:
                bins[cx + dx, cy + dy].append((x, y, mask))
    tested = []
    for size in (2, 3):
        trials = 0
        patterns = tuple(product(signs, repeat=size))
        for positions in combinations(range(1, n), size):
            mask = sum(1 << j for j in positions)
            roots = [points[j] for j in positions]
            for pattern in patterns:
                trials += 1
                # Match this signed part plus the positive anchor against a pair.
                tx, ty = -scale, 0
                for sign, (x, y) in zip(pattern, roots):
                    tx -= sign * x
                    ty -= sign * y
                for x, y, occupied in bins.get((tx // side, ty // side), ()):
                    if not mask & occupied and max(abs(x - tx), abs(y - ty)) <= width:
                        raise ArithmeticError("The conservative square contains a candidate")
        assert trials == comb(n - 1, size) * 2**size
        tested.append(trials)
    print(f"n={n} signed pair/triple queries={tested} "
          "eligible five/six-term words=0 raw dual minimum>7")


if __name__ == "__main__":
    for degree in (64, 128):
        check(degree)
        check_witness(degree)
