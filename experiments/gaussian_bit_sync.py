"""Synchronized Gaussian binary score transfer without forming half labels."""

from functools import cache
from itertools import product
from math import isqrt


def energy(word):
    return sum(x * x for x in word)


def native(word, p, omega):
    return sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p == 0


def words_through(n, cap):
    if n == 0:
        yield ()
        return
    radius = isqrt(cap)
    for x in range(-radius, radius + 1):
        for tail in words_through(n - 1, cap - x * x):
            yield (x,) + tail


def gaussian_gcd(a, b):
    while b != (0, 0):
        norm = b[0] ** 2 + b[1] ** 2
        u = (2 * (a[0] * b[0] + a[1] * b[1]) + norm) // (2 * norm)
        v = (2 * (a[1] * b[0] - a[0] * b[1]) + norm) // (2 * norm)
        a, b = b, (a[0] - u * b[0] + v * b[1], a[1] - u * b[1] - v * b[0])
    return a


def center(value, p):
    return (value + p // 2) % p - p // 2


def signed_bit(value, bit):
    digit = (abs(value) >> bit) & 1
    return -digit if value < 0 else digit


def chart_count(n, p, omega, budget):
    m = n // 2
    quarter = pow(omega, m, p)
    assert quarter**2 % p == p - 1
    a, b = gaussian_gcd((p, 0), (-quarter, 1))
    assert a * a + b * b == p
    sites = tuple(i for i in range(n) if i not in (0, m))
    weights = tuple(
        (center(a * pow(omega, i, p), p), center(-b * pow(omega, i, p), p))
        for i in sites
    )
    intervals = []
    for pair in weights:
        first = min((abs(x) & -abs(x)).bit_length() - 1 for x in pair if x)
        last = max(abs(x).bit_length() for x in pair) - 1
        intervals.append((first, last))
    live_width = max(
        sum(lo <= j <= hi for lo, hi in intervals) for j in range(p.bit_length())
    )
    side_width = max(
        sum(i < m and lo <= j <= hi for i, (lo, hi) in zip(sites, intervals))
        for j in range(p.bit_length())
    )

    right = budget // 2
    left = (budget - 1) // 2

    @cache
    def moves(j, assigned, qleft, qright, payload_cap):
        old = dict(assigned)
        starting = [k for k, (lo, _) in enumerate(intervals) if lo == j]
        menus = []
        for k in starting:
            cap = left - qleft if sites[k] < m else right - qright
            radius = isqrt(max(0, min(cap, payload_cap - qleft - qright)))
            menus.append(range(-radius, radius + 1))
        result = []
        for additions in product(*menus):
            ql, qr = qleft, qright
            for k, digit in zip(starting, additions):
                if sites[k] < m:
                    ql += digit * digit
                else:
                    qr += digit * digit
            if ql > left or qr > right or ql + qr > payload_cap:
                continue
            current = old | dict(zip(starting, additions))
            sums = tuple(
                sum(
                    signed_bit(weights[k][axis], j) * digit
                    for k, digit in current.items()
                )
                for axis in (0, 1)
            )
            following = tuple(
                sorted(
                    (k, digit) for k, digit in current.items() if intervals[k][1] > j
                )
            )
            result.append((sums, following, ql, qr, tuple(zip(starting, additions))))
        return tuple(result)

    cap = isqrt(budget)
    wrap = isqrt((n - 2) * budget) + 2
    chart_count = 0
    witness = None
    moves_tested = 0
    peak = 0
    for a0, b0 in product(range(-cap, cap + 1), repeat=2):
        pivot_energy = a0 * a0 + b0 * b0
        if not 0 < pivot_energy <= budget:
            continue
        c = (a0 + quarter * b0) % p
        shift = (center(a * c, p), center(-b * c, p))
        for kx, ky in product(range(-wrap, wrap + 1), repeat=2):
            constants = shift[0] - kx * p, shift[1] - ky * p
            length = 1 + max(
                max(abs(x).bit_length() for x in constants),
                max(hi for _, hi in intervals) + 1,
            )
            states = {(0, 0, (), 0, 0): (1, (0,) * len(sites))}
            for j in range(length):
                cx0, cy0 = (signed_bit(t, j) for t in constants)
                out = {}
                for (cx, cy, assigned, qleft, qright), (count, path) in states.items():
                    for (x, y), following, ql, qr, added in moves(
                        j, assigned, qleft, qright, budget - pivot_energy
                    ):
                        moves_tested += 1
                        qx, qy = x + cx + cx0, y + cy + cy0
                        if qx % 2 or qy % 2:
                            continue
                        key = (qx // 2, qy // 2, following, ql, qr)
                        if key in out:
                            previous, representative = out[key]
                            out[key] = previous + count, representative
                        else:
                            word = list(path)
                            for k, digit in added:
                                word[k] = digit
                            out[key] = count, tuple(word)
                states = out
                peak = max(peak, len(states))
                if not states:
                    break
            for (cx, cy, assigned, _, _), (count, path) in states.items():
                if cx or cy or assigned:
                    continue
                chart_count += count
                word = [0] * n
                word[0], word[m] = a0, b0
                for i, digit in zip(sites, path):
                    word[i] = digit
                assert native(word, p, omega) and energy(word) <= budget
                if witness is None or energy(word) < energy(witness):
                    witness = tuple(word)
    print(
        f"n={n} p={p} cap={budget} side_width={side_width} combined_width={live_width} "
        f"peak_states={peak} packet_tests={moves_tested} fixed_chart_words={chart_count}"
    )
    return chart_count, witness


def verify(n, p, omega, cap):
    first = None
    for budget in range(1, cap + 1):
        count, witness = chart_count(n, p, omega, budget)
        if count:
            first = budget
            assert energy(witness) == first
            break
    assert first is not None
    audit = [w for w in words_through(n, cap) if any(w) and native(w, p, omega)]
    assert min(map(energy, audit)) == first
    m = n // 2
    chart = [
        w
        for w in audit
        if energy(w) <= first
        and (w[0] or w[m])
        and energy(w[1:m]) <= (first - 1) // 2
        and energy(w[m + 1 :]) <= first // 2
    ]
    assert len(chart) == count
    print(f"verified minimum={first} chart_words={count} witness={witness}")


if __name__ == "__main__":
    verify(8, 337, 191, 6)
