"""Run the native target selections and exhaustive small-input cross-checks.

    python3 experiments/replay_native_targets.py

Uses only the standard library. The large prime is tested by the orbit
selector and the independent fiber price. The three smaller published rows
also run the residue table and an exact-energy bitset reference.
"""

from math import isqrt

if __package__:
    from .gaussian_terminal import price
    from .native_target_selection import select_orbit, select_table
else:
    from gaussian_terminal import price
    from native_target_selection import select_orbit, select_table


# n, p, omega, minimum, cumulative build words, cumulative query words, label bits
PUBLISHED = (
    (8, 97, 8, 4, 17, 20, 16),
    (64, 65537, 13987, 3, 2, 14, 368),
    (64, 67073, 1266, 4, 129, 135, 462),
    (128, 4294968833, 3579871529, 6, 32771, 33154, 1946),
)


def bitset_minimum(n, p, omega):
    """Compute the least positive energy, using one bit per reachable residue."""
    mask = (1 << p) - 1
    cap = 1
    while True:
        reachable = [1] + [0] * cap
        weight = 1
        for _ in range(n):
            updated = reachable.copy()
            for energy, bits in enumerate(reachable):
                if not bits:
                    continue
                for magnitude in range(1, isqrt(cap - energy) + 1):
                    dest = energy + magnitude * magnitude
                    for digit in (magnitude, -magnitude):
                        shift = (digit * weight) % p
                        updated[dest] |= ((bits << shift) & mask) | (bits >> (p - shift))
            reachable = updated
            weight = weight * omega % p
        for energy in range(1, cap + 1):
            if reachable[energy] & 1:
                return energy
        cap *= 2


def reference_label(word, k):
    """Compute Gaussian coefficients via the inverse numerator of w.

    For t=m/2 the continuant recurrence below gives
    (A-B*(Y+Y^-1))*kernel = N(w) in Z[Y]/(Y^m+1). Projection
    to the Gaussian field keeps positions 0 and t of kernel*z.
    """
    even, odd = word[::2], word[1::2]
    m = len(even)
    t = m // 2
    delta = [odd[0] + odd[-1]] + [odd[i] - odd[i - 1] for i in range(1, m)]
    z = [value - k * d for value, d in zip(even, delta)]
    b = k * k
    a = 1 + 2 * b
    continuants = [1, a]
    for _ in range(2, t):
        continuants.append(a * continuants[-1] - b * b * continuants[-2])
    half = [b**i * continuants[t - 1 - i] for i in range(t)]
    kernel = half + [0] + [-value for value in reversed(half[1:])]

    def coefficient(j):
        return sum(value * (kernel[j - i] if i <= j else -kernel[j - i])
                   for i, value in enumerate(z))

    return coefficient(0), coefficient(t)


def verify_word(word, n, p, omega, result):
    assert len(word) == n and all(isinstance(c, int) for c in word)
    assert sum(c * c for c in word) == result.optimum > 0
    residue = 0
    for c in reversed(word):
        residue = (residue * omega + c) % p
    assert residue == 0
    assert reference_label(word, result.k) == result.target


def verify_selection(n, p, omega, result, expected):
    assert result.optimum == expected
    assert abs(2 * result.k) < p and (result.k * (1 - omega**2) + omega) % p == 0
    real, imag = result.target
    assert (real + pow(omega, n // 2, p) * imag) % p == 0
    if result.witness is not None:
        verify_word(result.witness, n, p, omega, result)
    cost, even, odd = price(n // 2, result.k, result.target, nonzero=True)
    assert cost == expected
    word = tuple(c for pair in zip(even, odd) for c in pair)
    verify_word(word, n, p, omega, result)


def published_rows():
    print('n  p  omega  min  build  query  label_bits  selected_word(index,coefficient)')
    for n, p, omega, optimum, build, query, bits in PUBLISHED:
        orbit = select_orbit(n, p, omega)
        verify_selection(n, p, omega, orbit, optimum)
        assert orbit.witness is not None
        assert (orbit.build_count, orbit.query_count) == (build, query)
        assert max(abs(value).bit_length() for value in orbit.target) == bits
        # The table and bitset allocate space in the numerical modulus.
        if p <= 67073:
            reference = bitset_minimum(n, p, omega)
            assert reference == optimum
            verify_selection(n, p, omega, select_table(n, p, omega), reference)
        nonzero = [(i, c) for i, c in enumerate(orbit.witness) if c]
        print(n, p, omega, optimum, build, query, bits, nonzero, flush=True)


def small_triples():
    totals = []
    for n in (4, 8, 16):
        count = 0
        for p in range(2 * n + 1, 258, 2 * n):
            if any(p % divisor == 0 for divisor in range(2, isqrt(p) + 1)):
                continue
            for omega in range(1, p):
                if pow(omega, n, p) != p - 1:
                    continue
                reference = bitset_minimum(n, p, omega)
                orbit = select_orbit(n, p, omega)
                assert orbit.witness is not None
                verify_selection(n, p, omega, orbit, reference)
                verify_selection(n, p, omega, select_table(n, p, omega), reference)
                count += 1
        totals.append(count)
    assert totals == [44, 48, 48]
    print(f'{sum(totals)} small triples passed (degrees 4, 8, 16: {totals}).')


if __name__ == '__main__':
    published_rows()
    small_triples()
