"""Check arithmetic source changes on exact native coefficient charts."""

from collections import Counter
from math import comb

from flint import fmpz
from joint_raw_target import brute_words
from overflow_regression_cuts import first_overflow, terminal_targets


def consecutive_cube():
    n = 64
    prime = 105312291668557186697918027683670432318895095400549111254310978049
    root = 100565021806602599317774497773751139014431395937064296644601994449
    sites = range(20, 44)
    budget = len(sites)
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    # Every nonzero native norm at this grade would be a multiple of prime.
    assert (4 * budget) ** (n // 2) < prime
    weights = [
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    ]
    scale, live, edges, _, width = first_overflow(weights, prime, budget, budget)
    assert scale == 1 and width == budget + 1
    state = (0, 0)
    for i, row in enumerate(edges):
        transitions = {(src, digit): (dest, error) for src, dest, digit, error in row}
        if i in sites:
            positive, negative = transitions[state, 1], transitions[state, -1]
            assert positive == (negative[0], -negative[1])
            state = positive[0]
        else:
            state, error = transitions[state, 0]
            assert error == 0
        if i + 1 == n // 2:
            assert state == (12, 0) and state in live[n // 2]
    assert state == (budget, 0) and (state, 0) in set(
        terminal_targets(edges, prime, scale)
    )

    labels = {sign * weights[i] % prime for sign in (-1, 1) for i in sites}
    assert len(labels) == 2 * budget
    pivot_inverse = pow(weights[sites.start], -1, prime)
    stabilizer = {
        label * pivot_inverse % prime
        for label in labels
        if {label * pivot_inverse * r % prime for r in labels} == labels
    }
    assert stabilizer == {1, prime - 1}
    assert sum(weights[i] ** 2 for i in sites) % prime

    # The images in R/(1+i) have these distinct exponents over F2.
    dyadic_rank = len({i % (n // 2) for i in sites})
    assert dyadic_rank == budget
    print(
        f"n={n}, Q={scale}, width={width}, {2**budget:,} sign paths, "
        f"{len(stabilizer)} native-preserving block isometries, "
        f"dyadic half-scale index {2**dyadic_rank:,}"
    )


def dyadic_shell():
    n = 16
    # After X=U+1, each lowest set bit gives the (1+X)-valuation modulo two.
    images = [sum((comb(i, j) % 2) << j for j in range(i + 1)) for i in range(n)]
    poles = Counter()
    for i in range(n):
        for j in range(i):
            reduced = images[i] ^ images[j]
            valuation = (reduced & -reduced).bit_length() - 1
            poles[n - valuation] += 4
    assert min(poles) == n // 2 and poles[n // 2] == 2 * n
    print(
        f"n={n}, all {sum(poles.values())} eligible signed binomials, first dyadic pole {min(poles)}"
    )


def affine_fold():
    n, prime, root = 8, 337, 191
    anchor = (-2, -1, -1, -1, 0, 0, 0, 0)
    weights = [pow(root, i, prime) for i in range(n)]
    assert sum(a * w for a, w in zip(anchor, weights)) % prime == 0
    energy = sum(a * a for a in anchor)
    assert energy == 7
    residue = 1
    nearest = min((residue, residue - energy), key=abs)
    shell = Counter()
    cell = Counter()
    for word in brute_words(n, 20):
        q = sum(x * x for x in word)
        if not q or sum(w * x for w, x in zip(weights, word)) % prime:
            continue
        reading = sum(a * x for a, x in zip(anchor, word))
        shell[q] += 1
        if reading % energy == residue:
            cell[q, reading] += 1
            step = (reading - nearest) // energy
            projected = tuple(x - step * a for a, x in zip(anchor, word))
            assert sum(w * x for w, x in zip(weights, projected)) % prime == 0
            assert sum(x * x for x in projected) <= q
            assert sum(a * x for a, x in zip(anchor, projected)) == nearest
    minimum = min(shell)
    assert minimum == 6 and shell[minimum] == 16
    assert {reading: count for (q, reading), count in cell.items() if q == minimum} == {
        1: 4
    }
    assert cell[20, 8] > 0 and nearest != 8
    print(
        f"n={n}, p={prime}, cell 1 mod 7, nearest row {nearest} retains all four cell minima"
    )


if __name__ == "__main__":
    consecutive_cube()
    dyadic_shell()
    affine_fold()
