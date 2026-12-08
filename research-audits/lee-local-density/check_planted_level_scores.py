"""Exhaust the signed words of a small two-level quadratic-score example."""

from itertools import combinations, product


BLOCK, SITES = 32, 8
DEGREE = BLOCK * SITES
CLASSES = (0, 1, 6, 15)
PLANT = (5, 0, 6, 1)
SIGNS = (1, -1, 1, -1)
D = len(CLASSES)
PAIRS = tuple(combinations(range(D), 2))
PATTERNS = tuple(product(range(2), repeat=D))


def objective(bits, depth, threshold):
    delta = [b - ((k >> depth) & 1) for b, k in zip(bits, PLANT)]
    if depth == 0:
        left = right = active = delta[0]
    else:
        left, right, active = delta[0] + delta[1], delta[2], delta[0]
    vertices, edges = 2, 1
    penalty = 1 + 2 * vertices * D * (1 + D) + 2 * edges * D**2 + 2 * vertices * D
    # Twice the rational objective in the proof.
    return (2 * penalty * sum(v * (v - 1) for v in (left, right, active))
            + (2 * threshold - 1) * active - 2 * (left + right)
            + 4 * left * right + 4 * (left + right) * (1 - active))


def signed_term(exponent, value):
    winding, site = divmod(exponent, DEGREE)
    return site, -value if winding % 2 else value


def physical_lags(word):
    lags = {}
    for i, a in word:
        for j, b in word:
            site, value = signed_term(i - j, a * b)
            lags[site] = lags.get(site, 0) + value
    return lags


def tables(depth, threshold):
    step = 1 << depth
    allowed = [[k for k in range(SITES)
                if (k // 4, k % step) == (p // 4, p % step)] for p in PLANT]
    mask = {}
    unary = [{} for _ in CLASSES]
    for i, sites in enumerate(allowed):
        for k in sites:
            site = CLASSES[i] + BLOCK * k
            mask[site] = SIGNS[i]
            unary[i][site] = SIGNS[i] * (-1 if (k >> depth) & 1 else 1)
    pairs = []
    for i, j in PAIRS:
        row = {}
        for diff in range(min(allowed[i]) - max(allowed[j]),
                          max(allowed[i]) - min(allowed[j]) + 1):
            numerator = diff - PLANT[i] % step + PLANT[j] % step
            if numerator % step:
                continue
            sign = SIGNS[i] * SIGNS[j] * (-1 if (numerator // step) % 2 else 1)
            site, value = signed_term(CLASSES[i] - CLASSES[j] + BLOCK * diff, sign)
            assert site not in row
            row[site] = value
        pairs.append(row)
    features = [()] + [(i,) for i in range(D)] + list(PAIRS)
    coefficients = [
        sum(objective(bits, depth, threshold) *
            (-1 if sum(bits[i] for i in indices) % 2 else 1) for bits in PATTERNS)
        for indices in features
    ]
    return mask, unary, pairs, coefficients, 1 + sum(abs(c) for c in coefficients)


def evaluate(stage, word, lags):
    mask, unary, pairs, coefficients, penalty = stage
    matches = sum(mask.get(i, 0) * a for i, a in word)
    readings = [1] + [sum(row.get(i, 0) * a for i, a in word) for row in unary]
    readings.extend(sum(lags.get(i, 0) * a for i, a in row.items()) for row in pairs)
    assert all(abs(x) <= 1 for x in readings)
    return sum(x * y for x, y in zip(readings, coefficients)) + penalty * (D - matches)


def main():
    banks = {k: [tables(j, k) for j in (0, 1)] for k in (1, 2)}
    base = 2 + max((2 * D + 1) * stage[-1] for bank in banks.values() for stage in bank)
    least = {k: None for k in banks}
    checked = 0
    for positions in product(range(SITES), repeat=D):
        for signs in product((1, -1), repeat=D):
            word = [(c + BLOCK * x, a) for c, x, a in zip(CLASSES, positions, signs)]
            lags = physical_lags(word)
            if signs == SIGNS:
                rotated = [signed_term(i + DEGREE - 3, a) for i, a in word]
                assert lags == physical_lags(rotated)
            for k, bank in banks.items():
                scores = [evaluate(stage, word, lags) for stage in bank]
                for j, value in enumerate(scores):
                    permitted = signs == SIGNS and all(
                        (x // 4, x % (1 << j)) == (p // 4, p % (1 << j))
                        for x, p in zip(positions, PLANT))
                    if permitted:
                        bits = [(x >> j) & 1 for x in positions]
                        assert value == len(PATTERNS) * objective(bits, j, k)
                    else:
                        assert value > 0
                assert scores[0] >= 0
                score = base * scores[0] + scores[1]
                if least[k] is None or score < least[k]:
                    least[k] = score
            checked += 1
    assert least == {1: -len(PATTERNS), 2: 0}
    print(f"Checked {checked} signed words at two depths per threshold.")
    print(f"Minimum scores (scale {2 * len(PATTERNS)} relative to the proof): {least}")


if __name__ == "__main__":
    main()
