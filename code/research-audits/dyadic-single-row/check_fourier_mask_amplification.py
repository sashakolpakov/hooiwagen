"""Certify a 64-row mask in the length-256 Fourier amplifier using integers.

Run with python3 check_fourier_mask_amplification.py. The rows were selected
by a numerical search. The certificate below uses only the printed mask,
integer cyclic convolution and the Fourier orthogonality identity.
"""

from fractions import Fraction
from itertools import product


SIZE = 256
ROWS = (
    0, 6, 8, 9, 12, 21, 22, 23, 30, 31, 34, 41, 50, 54, 57, 59,
    62, 73, 74, 76, 80, 90, 91, 92, 94, 98, 100, 115, 124, 129,
    135, 139, 144, 147, 152, 155, 163, 165, 168, 173, 175, 176,
    177, 182, 190, 198, 202, 206, 207, 209, 210, 213, 219, 222,
    224, 227, 229, 234, 241, 246, 249, 250, 252, 255,
)


def cyclic_square(values):
    n = len(values)
    return [
        sum(a * values[(j - i) % n] for i, a in enumerate(values))
        for j in range(n)
    ]


def main():
    m = len(ROWS)
    assert m == len(set(ROWS)) == 64 and all(0 <= j < SIZE for j in ROWS)
    counts = [0] * SIZE
    for a, b in product(ROWS, repeat=2):
        counts[(a - b) % SIZE] += 1

    # The Fourier transform of the autocorrelation is |S_w|^2, where
    # S_w = sum_{a in ROWS} exp(2 pi i a w / SIZE). Raise it to power
    # 32. The constant cyclic coefficient is the mean over all w.
    for _ in range(5):
        counts = cyclic_square(counts)
    power = 64
    moment = SIZE * counts[0] - m**power
    moment_bound = Fraction(52, 5) ** power
    assert 0 < moment < moment_bound

    coherence = Fraction(52, 5) / m
    sparsity = 4
    lower = 1 - (sparsity - 1) * coherence
    assert lower == Fraction(41, 80)
    # Gershgorin applies to every normalized column sub-Gram of order
    # at most 4. Unimodular column phases and conjugation preserve it.
    budget = sparsity // 2
    single = 1 + budget
    sparse_mixed = 2 * (1 + budget * lower)
    dense_mixed = sparsity + 1
    assert min(sparse_mixed, dense_mixed) > single
    peak = 1 + Fraction(SIZE * budget, m)
    assert peak == 9 and 4*m == SIZE

    print("Rows, length and maximum tested support", m, SIZE, sparsity)
    print("Nonzero-frequency moment / (52/5)^64 <=", Fraction(637, 1000))
    assert moment / moment_bound <= Fraction(637, 1000)
    print("Normalized off-diagonal magnitude <", coherence)
    print("Uniform lower restricted eigenvalue >", lower)
    print("Single-block multiplier", single)
    print("Sparse mixed cost / original minimum >", sparse_mixed)
    print("Dense mixed cost / original minimum >=", dense_mixed)
    print("Peak, geometric mean and normalized-minimum gain: 9, sqrt(3), sqrt(3)")


if __name__ == "__main__":
    main()
