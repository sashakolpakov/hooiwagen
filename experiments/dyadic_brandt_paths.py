"""Exact diagonal counts through radius n-2 at the written dyadic maximal order.

For these radii a conjugator of either parity reduces to a norm-one quaternion
whose two cyclotomic lanes lie in (1/2)R. Enumerate the integral double of
that quaternion by ordinary coefficient energy and test the full field norm.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product


def correlation(word, n):
    """Nonconstant half of the coefficients of word times its conjugate."""
    values = [0] * (n // 2 - 1)
    for (i, x), (j, y) in combinations(word, 2):
        lag = j - i
        if lag < n // 2:
            values[lag - 1] += x * y
        elif lag > n // 2:
            values[n - lag - 1] -= x * y
    return tuple(values)


def unit_numerators(n):
    """Yield every integral pair with reduced norm 4, exactly once."""
    lanes = {}
    for energy in (1, 2, 3):
        table = defaultdict(list)
        for sites in combinations(range(n), energy):
            for signs in product((-1, 1), repeat=energy):
                word = tuple(zip(sites, signs))
                table[correlation(word, n)].append(word)
        lanes[energy] = table

    # A single nonzero lane has field norm-product 4. Its dyadic valuation
    # equals that of 2 and it has no odd divisor, so it is 2 times a root of
    # unity (Kronecker). Two nonempty lanes have energies 1+3, 2+2, or 3+1.
    for i in range(n):
        for sign in (-2, 2):
            word = ((i, sign),)
            yield word, ()
            yield (), word
    for energy in (1, 2, 3):
        for key, first in lanes[energy].items():
            opposite = tuple(-v for v in key)
            yield from product(first, lanes[4 - energy].get(opposite, ()))


def normal_word(coefficients):
    return tuple(sorted((j, a) for j, a in coefficients.items() if a))


def subtract(first, second):
    coefficients = dict(first)
    for j, a in second:
        coefficients[j] = coefficients.get(j, 0) - a
    return normal_word(coefficients)


@lru_cache(maxsize=None)
def pi_valuation(word, n):
    """v_(1-zeta), by first reading the polynomial modulo 2 at X=1+T."""
    if not word:
        return 10 * n
    if all(a % 2 == 0 for _, a in word):
        return n + pi_valuation(tuple((j, a // 2) for j, a in word), n)
    mask = 0
    for j, a in word:
        if a % 2:
            # The binary expansion of 3^j is not (1+T)^j in general.
            # Lucas's theorem gives exactly the submasks of j.
            subset = j
            while True:
                mask ^= 1 << subset
                if subset == 0:
                    break
                subset = (subset - 1) & j
    return (mask & -mask).bit_length() - 1


def radius(u, v, n, parity):
    # In the R-basis 1,(1+S)/lambda, the coefficients are u-v and lambda*v.
    # Divide by 2 and multiply by pi^parity on the left. The negative of the
    # smaller local elementary divisor is the least central clearing power.
    minimum = min(pi_valuation(subtract(u, v), n), 2 + pi_valuation(v, n))
    minimum += parity - n
    clearing = -(minimum // 2)
    assert clearing >= 0
    return parity + 2 * clearing


def direct_degree_eight():
    """Independent full ambient ball, negacyclic product, and exact pi division."""
    n = 8

    def valuation(coeff):
        if not any(coeff):
            return 10 * n
        value = 0
        while sum(coeff) % 2 == 0:
            quot = [(2 * coeff[0] - sum(coeff)) // 2]
            for entry in coeff[1:]:
                quot.append(quot[-1] + entry)
            coeff = quot
            value += 1
        return value

    def coordinates():
        for site in range(2 * n):
            for a in (-2, 2):
                x = [0] * (2 * n)
                x[site] = a
                yield x
        for sites in combinations(range(2 * n), 4):
            for signs in product((-1, 1), repeat=4):
                x = [0] * (2 * n)
                for site, sign in zip(sites, signs):
                    x[site] = sign
                yield x

    counts = Counter()
    for x in coordinates():
        u, v = x[:n], x[n:]
        norm = [0] * n
        for lane in (u, v):
            for i, a in enumerate(lane):
                for j, b in enumerate(lane):
                    norm[(i - j) % n] += (1 if i >= j else -1) * a * b
        if norm != [4] + [0] * (n - 1):
            continue
        m = min(valuation([a - b for a, b in zip(u, v)]), 2 + valuation(v))
        for parity in (0, 1):
            k = parity - 2 * ((m - n + parity) // 2)
            if k <= n - 2:
                counts[k] += 1
    return counts


def diagonal(n):
    counts = Counter()
    total = 0
    for u, v in unit_numerators(n):
        total += 1
        for parity in (0, 1):
            k = radius(u, v, n, parity)
            if k <= n - 2:
                counts[k] += 1
    stabilizer = counts[0]
    if n == 8:
        assert counts == direct_degree_eight()
    assert stabilizer == 4 * n
    assert all(c % stabilizer == 0 for c in counts.values())
    values = {k: c // stabilizer for k, c in sorted(counts.items())}
    assert values[1] == 1 and min(k for k in values if k > 1) == n // 2 - 2
    # The explicit witness is (1+i)(1+S)/2, with i=zeta^(n/2).
    witness = ((0, 1), (n // 2, 1))
    assert correlation(witness, n) == (0,) * (n // 2 - 1)
    assert radius(witness, witness, n, 0) == n // 2 - 2
    print(f"n={n}, norm-four numerators={total}, stabilizer={stabilizer}, "
          f"nonzero diagonal k<=n-2: {values}")


if __name__ == "__main__":
    for degree in (8, 16, 32):
        diagonal(degree)
