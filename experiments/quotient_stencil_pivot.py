"""Complete the native pivot directly on an unknown quotient's digit tape."""

from math import isqrt

from joint_raw_target import brute_words


def expansion(value, base):
    digits = []
    while value:
        value, digit = divmod(value, base)
        digits.append(digit)
    return digits


def coordinate_order(n, exponent):
    result = []
    for i in range(n):
        e = exponent * i % (2 * n)
        result.append((e % n, 1 if e < n else -1))
    assert len({i for i, _ in result}) == n
    return result


def midpoint_isometry(word):
    n = len(word)
    cap = sum(x * x for x in word) // 2
    columns = [x * x for x in word]
    for t in range(n):
        left = sum(columns[(t + i) % n] for i in range(n // 2))
        right = sum(columns[(t + i) % n] for i in range(n // 2 + 1, n))
        if left <= cap and right <= cap:
            return tuple(word[(t + i) % n] * (1 if t + i < n else -1) for i in range(n))
    raise AssertionError("The single physical midpoint did not balance the orbit")


def native_quotient_dp(n, p, base, exponent, bound, pivot):
    physical = coordinate_order(n, exponent)
    magnitude = isqrt(bound)
    side_cap = bound // 2
    max_sum = magnitude * (base**n - 1) // (base - 1)
    q_count = len(expansion(max_sum // p, base))
    p_digits = expansion(p, base)
    all_taps = [(i, a) for i, a in enumerate(p_digits) if a]
    high_tap = all_taps[-1][0]
    unit = pow(p_digits[0], -1, base)
    depth = max(n, q_count + high_tap)
    c_cap = (magnitude + base - 2) // (base - 1) + sum(p_digits)

    states = {(0, (), 0, 0, False): (0, ())}
    live = []
    peak = 1
    attempts = 0
    for layer in range(depth):
        current = live + ([layer] if layer < q_count else [])
        following = [j for j in current if j + high_tap > layer]
        following_slots = [current.index(j) for j in following]
        old_taps = [
            (live.index(layer - i), a) for i, a in all_taps[1:] if layer - i in live
        ]
        digits = range(-magnitude, magnitude + 1) if layer < n else (0,)
        nxt = {}
        for (carry, old, left, right, nonzero), (energy, prefix) in states.items():
            foreign = sum(a * old[i] for i, a in old_taps)
            for x in digits:
                attempts += 1
                cost = energy + x * x
                if cost > bound:
                    continue
                if layer < n:
                    site, _ = physical[layer]
                    next_left = left + (x * x if site < pivot else 0)
                    next_right = right + (x * x if site > pivot else 0)
                else:
                    next_left, next_right = left, right
                if max(next_left, next_right) > side_cap:
                    continue
                need = carry + x - foreign
                if layer < q_count:
                    new_k = unit * need % base
                    need -= p_digits[0] * new_k
                    row_values = old + (new_k,)
                else:
                    row_values = old
                out, rem = divmod(need, base)
                if rem or abs(out) > c_cap or (layer == depth - 1 and out):
                    continue
                key = (
                    out,
                    tuple(row_values[j] for j in following_slots),
                    next_left,
                    next_right,
                    nonzero or bool(x),
                )
                if key not in nxt or cost < nxt[key][0]:
                    nxt[key] = (cost, prefix + ((x,) if layer < n else ()))
        live, states = following, nxt
        peak = max(peak, len(states))

    survivors = [item for state, item in states.items() if state[-1]]
    if not survivors:
        return None, peak, attempts, max_sum // p
    energy, digits = min(survivors)
    result = [0] * n
    for (i, sign), x in zip(physical, digits):
        result[i] = sign * x
    assert sum(x * x for x in result) == energy
    return result, peak, attempts, max_sum // p


def main():
    n, p, omega = 16, 641, 160
    cap = p.bit_length()
    assert cap <= n
    base, exponent = min((pow(omega, k, p), k) for k in range(1, 2 * n, 2))
    assert base == 4
    pivot = n // 2
    found, peak, attempts, quotient_bound = native_quotient_dp(
        n, p, base, exponent, cap, pivot
    )
    h = [pow(omega, i, p) for i in range(n)]
    assert found and sum(x * a for x, a in zip(found, h)) % p == 0

    audit = [
        (sum(x * x for x in word), word)
        for word in brute_words(n, 4)
        if any(word) and sum(x * a for x, a in zip(word, h)) % p == 0
    ]
    optimum = min(e for e, _ in audit)
    assert optimum == sum(x * x for x in found) == 4 and len(audit) == 96
    for e, word in audit:
        shifted = midpoint_isometry(word)
        assert sum(x * a for x, a in zip(shifted, h)) % p == 0
        assert (
            max(
                sum(x * x for x in shifted[:pivot]),
                sum(x * x for x in shifted[pivot + 1 :]),
            )
            <= e // 2
        )
    restricted, peak_fixed, attempts_fixed, _ = native_quotient_dp(
        n, p, base, exponent, optimum, pivot
    )
    assert restricted and sum(x * x for x in restricted) == optimum
    assert sum(x * a for x, a in zip(restricted, h)) % p == 0
    print(
        f"native p{p}, input ceiling {cap}, fixed pivot {pivot}, acquired base {base}, exact minimum {optimum}"
    )
    print(
        f"integer quotient ≤{quotient_bound:,} without listing; peak states {peak:,}, trials {attempts:,}"
    )
    print(
        f"at exact cap: {peak_fixed:,} peak states and {attempts_fixed:,} trials, all 96 rotations audited"
    )


def second_fixture():
    n, p, omega, cap = 32, 641, 2, 5
    row = [pow(omega, i, p) for i in range(n)]
    assert pow(omega, n, p) == p - 1 and (row[1] - 2) % p == 0
    found, peak, attempts, quotient_bound = native_quotient_dp(n, p, 2, 1, cap, n // 2)
    assert found and sum(x * a for x, a in zip(found, row)) % p == 0
    audit = [
        sum(x * x for x in word)
        for word in brute_words(n, 3)
        if any(word) and sum(x * a for x, a in zip(word, row)) % p == 0
    ]
    assert min(audit) == sum(x * x for x in found) == 3
    print(
        f"native n{n}/p{p}/base2: fixed-pivot minimum 3, raw quotient ≤{quotient_bound:,}, "
        f"peak states {peak:,}, trials {attempts:,}"
    )


if __name__ == "__main__":
    main()
    second_fixture()
