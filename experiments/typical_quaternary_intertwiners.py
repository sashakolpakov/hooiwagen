"""Count every binary residue admitting a Type II graph lift in degrees 8 and 16."""
from hidden_quaternary_low_index import binary_mask, binary_valuation, conj, product4


def bits(mask, n):
    return [(mask >> i) & 1 for i in range(n)]


def rotate(mask, j, n):
    j %= n
    return ((mask << j) | (mask >> (n - j))) & ((1 << n) - 1)


def rank_and_contains(columns, target):
    pivots = {}
    for col in columns:
        while col:
            bit = col.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = col
                break
            col ^= pivots[bit]
    x = target
    while x:
        coord = x.bit_length() - 1
        if coord not in pivots:
            return len(pivots), False
        x ^= pivots[coord]
    return len(pivots), True


def number_of_lifts(alpha, n):
    """Linearize both the mod-four Gram and mod-eight diagonal test."""
    a = bits(alpha, n)
    abar = conj(a)
    gram = product4(a, abar)
    rhs4 = [(-int(i == 0) - x) % 4 for i, x in enumerate(gram)]
    parity_error = (7 - sum(a)) % 8
    if any(x % 2 for x in rhs4) or parity_error % 4:
        return 0
    target = binary_mask([x // 2 for x in rhs4]) | ((parity_error // 4) << n)
    cols = []
    for j in range(n):
        # e_j * abar + a * bar(e_j), in the binary cyclic ring.
        gcol = rotate(binary_mask(abar), j, n) ^ rotate(alpha, -j, n)
        cols.append(gcol | ((1 ^ a[j]) << n))
    rank, has = rank_and_contains(cols, target)
    return (1 << (n - rank)) if has else 0


def run(n):
    m = n // 2
    realized = []
    for alpha in range(1 << n):
        if alpha.bit_count() % 4 != 3:
            continue
        num = number_of_lifts(alpha, n)
        if num:
            assert num == 1 << m
            realized.append(alpha)
    assert len(realized) >= 1 << (m - 1)
    mask_half = (1 << m) - 1
    max_ball = {}
    mono_squares = set()
    smallest_direct = {}
    for a in realized:
        reduction = (a & mask_half) ^ (a >> m)
        max_ball[reduction] = max_ball.get(reduction, 0) + 1
        square = 0
        for j in range(n):
            if a >> j & 1:
                square ^= 1 << ((2 * j) % n)
        if square and not square & (square - 1):
            mono_squares.add(a)
        parity = [binary_mask(bits(a, n)[j::2]) for j in (0, 1)]
        t = 2 * min(m - binary_valuation(b, m) for b in parity)
        smallest_direct[t] = smallest_direct.get(t, 0) + 1
    print(f"n={n}: {len(realized)} residues, {1 << m} lifts per residue, "
          f"largest norm-one half-precision fiber {max(max_ball.values())} among lifts; "
          f"{len(mono_squares)} have monomial square")
    print(f"  least diagonal half-fold log2 overlap histogram: {sorted(smallest_direct.items())}")
    assert max(max_ball.values()) <= 1 << (m // 2 + 1)


if __name__ == "__main__":
    run(8)
    run(16)
