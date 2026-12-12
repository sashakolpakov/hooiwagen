"""Price a canonical midpoint chart without enumerating its anchor masks."""

from collections import defaultdict
from itertools import product
from math import isqrt
from time import perf_counter

from congruence_dither_anchors import (
    SplitBall,
    ball,
    dot,
    energy,
    native_rows,
    subtract,
)
from midpoint_rounding_concentration import signed_rotations
from native_rounding_bucket_readout import bucket_counts


def sign(digit):
    return -1 if digit < 0 else 1


def allocation_parameters(guide, cap):
    odd_values = {abs(digit) for digit in guide if digit % 2}
    if len(odd_values) > 1:
        raise ValueError("Expected at most one odd guide magnitude")
    baseline = tuple(sign(g) * (abs(g) // 2) for g in guide)
    step = next(iter(odd_values), 1)
    return baseline, (cap - energy(baseline)) // step


def halves(axis, guide, baseline, weights, prime, cap, grade, limit):
    result = defaultdict(list)
    visits = 0
    words = 0

    def walk(j, f, score, f_cost, right_base, right_lower, savings):
        nonlocal visits, words
        visits += 1
        if j == len(axis):
            strongest = sorted(savings, reverse=True)[:limit]
            if right_base - sum(value for value, _ in strongest) <= cap:
                result[score % prime, f_cost].append((f, right_base, strongest))
                words += 1
            return

        i = axis[j]
        digit_limit = isqrt(grade - f_cost)
        for value in range(-digit_limit, digit_limit + 1):
            right_cost = (baseline[i] - value) ** 2
            saving = 2 * sign(guide[i]) * value - abs(guide[i]) if guide[i] % 2 else 0
            local_lower = right_cost - max(0, saving)
            if right_lower + local_lower > cap:
                continue
            next_savings = (*savings, (saving, -i)) if saving > 0 else savings
            walk(
                j + 1,
                (*f, value),
                score + weights[i] * value,
                f_cost + value * value,
                right_base + right_cost,
                right_lower + local_lower,
                next_savings,
            )

    walk(0, (), 0, 0, 0, 0, ())
    return result, words, visits


def canonical_join(guide, weights, prime, cap, grade):
    baseline, limit = allocation_parameters(guide, cap)
    if limit < 0:
        return {}, (0, 0), 0, 0
    n = len(guide)
    split = n // 2
    left, n_left, v_left = halves(
        tuple(range(split)), guide, baseline, weights, prime, cap, grade, limit
    )
    right, n_right, v_right = halves(
        tuple(range(split, n)), guide, baseline, weights, prime, cap, grade, limit
    )

    pairs = {}
    trials = 0
    for (key, cost), left_records in left.items():
        for f_l, c_l, s_l in left_records:
            for f_r, c_r, s_r in right.get((-key % prime, grade - cost), ()):
                trials += 1
                chosen = sorted(s_l + s_r, reverse=True)[:limit]
                if c_l + c_r - sum(value for value, _ in chosen) > cap:
                    continue
                f = f_l + f_r
                x = list(baseline)
                for _, neg_i in chosen:
                    x[-neg_i] += sign(guide[-neg_i])
                x = tuple(x)
                y = subtract(x, f)
                assert energy(x) <= cap and energy(y) <= cap
                assert dot(weights, f) % prime == 0 and energy(f) == grade
                assert f not in pairs
                pairs[f] = (x, y)
    return pairs, (n_left, n_right), v_left + v_right, trials


def ambient_arm(guide, baseline, cap, grade, limit, threshold):
    states = {(0, 0, 0, False): 1}
    for i, g in enumerate(guide):
        local = []
        for f in range(-isqrt(grade), isqrt(grade) + 1):
            value = sign(g) * f
            if threshold is not None and i == -threshold[1] and value != threshold[0]:
                continue
            beneficial = bool(g % 2) and 2 * value > abs(g)
            upper = (
                limit > 0
                and beneficial
                and (threshold is None or (value, -i) >= threshold)
            )
            x = baseline[i] + upper * sign(g)
            local.append((f * f, (x - f) ** 2, upper, beneficial and not upper))
        following = defaultdict(int)
        for (f_cost, y_cost, used, omitted), count in states.items():
            for a, b, added, more in local:
                if f_cost + a <= grade and y_cost + b <= cap and used + added <= limit:
                    following[
                        f_cost + a, y_cost + b, used + added, omitted or more
                    ] += count
        states = following
    return sum(
        count
        for (f_cost, _, used, omitted), count in states.items()
        if f_cost == grade and (threshold is None or (used == limit and omitted))
    )


def ambient_count(guide, cap, grade):
    baseline, limit = allocation_parameters(guide, cap)
    if limit < 0:
        return 0
    count = ambient_arm(guide, baseline, cap, grade, limit, None)
    if 0 < limit < sum(g % 2 for g in guide):
        for i, g in enumerate(guide):
            if g % 2:
                for value in range(abs(g) // 2 + 1, isqrt(grade) + 1):
                    count += ambient_arm(
                        guide, baseline, cap, grade, limit, (value, -i)
                    )
    return count


def audit_ambient():
    cases = (
        ((-1, 1, -1, 1, 2, 0), 4, 7),
        ((3, -3, 3, 0, -2, 0), 7, 9),
        ((3, -3, 3, 0, -2, 0), 4, 7),
        ((2, -2, 0, 0), 3, 5),
    )
    for guide, cap, grade in cases:
        anchors = [
            x
            for x in product(*(range(g // 2, (g + 1) // 2 + 1) for g in guide))
            if energy(x) <= cap
        ]
        exact = sum(
            any(energy(subtract(x, f)) <= cap for x in anchors)
            for cost, f in ball(len(guide), grade)
            if cost == grade
        )
        assert ambient_count(guide, cap, grade) == exact


def main():
    audit_ambient()
    n, prime, root = 16, 4166689, 3129791
    weights = tuple(pow(root, i, prime) for i in range(n))
    rows = native_rows(prime, weights)
    incumbent = min(map(energy, rows))
    grade, cap = incumbent - 1, incumbent // 2
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    minima = set(SplitBall(prime, weights, grade).fiber(0, grade)) - {(0,) * n}
    assert len(minima) == 32 and {energy(f) for f in minima} == {grade}

    canonical_states = 0
    canonical_visits = 0
    canonical_trials = 0
    old_states = 0
    canonical_time = 0.0
    old_time = 0.0
    for idx, guide in enumerate(guides, 1):
        start = perf_counter()
        witnesses, sizes, visits, trials = canonical_join(
            guide, weights, prime, cap, grade
        )
        canonical_time += perf_counter() - start
        canonical_states += sum(sizes)
        canonical_visits += visits
        canonical_trials += trials

        start = perf_counter()
        original_count, _, left, right = bucket_counts(
            guide, weights, prime, cap, grade
        )
        old_time += perf_counter() - start
        old_states += left + right
        ambient = ambient_count(guide, cap, grade)
        ambient_pairs = bucket_counts(guide, weights, 1, cap, grade)[0]
        assert (original_count > 0) == bool(witnesses)
        assert witnesses.keys() <= minima
        assert len(witnesses) <= ambient <= ambient_pairs
        print(
            f"guide {idx}: canonical half records {sizes}, old {(left, right)}, "
            f"{len(witnesses)} physical hits; {ambient} ambient words from {ambient_pairs} pairs"
        )
        if witnesses:
            assert idx == 4 and len(witnesses) == 1
            ((f, (x, y)),) = witnesses.items()
            print(f"verified anchor={x}, opposite={y}, word={f}")
            break
    else:
        raise AssertionError("No occupied canonical chart")

    print(
        f"through first hit: {canonical_states} canonical half records versus "
        f"{old_states} old terminal states, {canonical_visits} canonical prefix visits, "
        f"{canonical_trials} exact-key joins"
    )
    print(f"charged transfers and joins: {canonical_time:.3f}s versus {old_time:.3f}s")


if __name__ == "__main__":
    main()
