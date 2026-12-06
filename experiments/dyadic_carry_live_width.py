"""Measure static carry width and unavoidable intervals on native split rows."""

N = 128
P = 4_294_968_833
OMEGA = 3_579_871_529
GRADE = 6


def centered(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


def valuation(value):
    magnitude = abs(value)
    return (magnitude & -magnitude).bit_length() - 1


def changed_interval(a0, a1, b0, b1):
    mask = (a0 ^ a1) | (b0 ^ b1)
    return (valuation(mask), mask.bit_length() - 1) if mask else None


def split_difference(value):
    if not value:
        return 0, 0, 0, 0
    v = valuation(value)
    odd = abs(value) >> v
    upper = ((odd + 1) // 2) << v
    lower = (odd // 2) << v
    if value > 0:
        return 0, upper, lower, 0
    return lower, 0, 0, upper


def peak(intervals, bits):
    return max(
        sum(
            interval is not None and interval[0] <= b < interval[1]
            for interval in intervals
        )
        for b in range(bits - 1)
    )


def run_row(row, bits):
    base = 1 << bits
    natural, recoded, mandatory = [], [], []
    for w in row:
        low = centered(w, base)
        even_a, odd_a, even_b, odd_b = split_difference(low)
        assert (odd_a - even_a - odd_b + even_b - w) % base == 0
        assert all(0 <= val < base for val in (even_a, odd_a, even_b, odd_b))
        raw = changed_interval(0, max(w, 0) % base, 0, max(-w, 0) % base)
        alternate = changed_interval(even_a, odd_a, even_b, odd_b)
        core = (valuation(low), abs(low).bit_length() - 2) if low else None
        if core and core[0] < core[1]:
            assert all(lo <= core[0] <= core[1] <= hi for lo, hi in (raw, alternate))
        natural.append(raw)
        recoded.append(alternate)
        mandatory.append(core)
    return tuple(peak(intervals, bits) for intervals in (natural, recoded, mandatory))


def main():
    assert pow(OMEGA, N, P) == P - 1
    powers = [pow(OMEGA, i, P) for i in range(N)]
    multipliers = [*range(1, 51), P // 3, P - 1]
    results, levels = [], []
    for t in multipliers:
        row = [centered(t * wi, P) for wi in powers]
        assert sum(w * w for w in row) ** N >= P ** (2 * N - 2)
        biggest = max(range(N), key=lambda i: abs(row[i]))
        others = [i for i in range(N) if i != biggest]
        magnitudes = [0] * N
        magnitudes[biggest], magnitudes[others[0]], magnitudes[others[1]] = 1, 2, 1
        assert sum(d * d for d in magnitudes) == GRADE
        score = sum(d * abs(w) for d, w in zip(magnitudes, row))
        level = score.bit_length() - 1
        levels.append(level)
        results.append(run_row(row, level + 1))
    for label, widths in zip(
        ("natural", "two-lane recoding", "mandatory"), zip(*results)
    ):
        print(f"{label} peak live interval count {min(widths)}..{max(widths)}")
    print(f"{len(results)} rows, attained strict bits {min(levels)}..{max(levels)}")


if __name__ == "__main__":
    main()
