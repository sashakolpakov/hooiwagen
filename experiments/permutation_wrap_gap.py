"""Recover a native companion by exact gaps in an occupied permutation fibre."""

from collections import Counter, defaultdict
from functools import cache
from itertools import pairwise, product
from math import factorial, isqrt, prod

from congruence_dither_anchors import SplitBall, dot, energy, native_rows, subtract
from midpoint_rounding_concentration import endpoint, signed_rotations


@cache
def local_profiles(length, bound):
    digits = tuple(v for v in range(-isqrt(bound), isqrt(bound) + 1) if v)

    def extend(j, used, cost, values):
        if j == len(digits):
            profile = tuple(sorted(values + (0,) * (length - used)))
            yield cost, sum(values), profile
            return
        v = digits[j]
        count_bound = min(length - used, (bound - cost) // (v * v))
        for count in range(count_bound + 1):
            yield from extend(
                j + 1, used + count, cost + count * v * v, values + (v,) * count
            )

    return tuple(extend(0, 0, 0, ()))


def profiles(anchor, groups, half, grade):
    local = (local_profiles(len(sites), half) for _, sites in groups)
    for profile in product(*local):
        qy = sum(q for q, _, _ in profile)
        if qy > half:
            continue
        pairing = sum(m * total for (m, _), (_, total, _) in zip(groups, profile))
        if energy(anchor) + qy - 2 * pairing == grade:
            yield tuple(values for _, _, values in profile)


@cache
def multiplicity(values):
    return factorial(len(values)) // prod(
        factorial(c) for c in Counter(values).values()
    )


def group_orders(row, p, sites):
    sorted_sites = sorted(sites, key=row.__getitem__)
    for cut in range(len(sites)):
        indices = tuple(sorted_sites[cut:] + sorted_sites[:cut])
        weights = tuple(
            row[i] + p * (j >= len(sites) - cut) for j, i in enumerate(indices)
        )
        gaps = tuple(b - a for a, b in pairwise(weights))
        assert all(gap > 0 for gap in gaps)
        yield cut, indices, weights, gaps


def gap_blocks(orders, values, slack, cap):
    blocks, size = [], 1
    for (_, sites, _, gaps), multiset in zip(orders, values):
        start = 0
        for end in (j for j, h in enumerate((*gaps, slack + 1), 1) if h > slack):
            block_values = tuple(multiset[start:end])
            size *= multiplicity(block_values)
            if size > cap:
                return None
            blocks.append((sites[start:end], block_values))
            start = end
    return size, blocks


def permutations(values):
    counts = Counter(values)

    def extend(prefix):
        if len(prefix) == len(values):
            yield prefix
            return
        for value in counts:
            if counts[value]:
                counts[value] -= 1
                yield from extend((*prefix, value))
                counts[value] += 1

    yield from extend(())


def candidates(blocks, n):
    for values in product(*(permutations(v) for _, v in blocks)):
        word = [0] * n
        for (sites, _), assignments in zip(blocks, values):
            for i, v in zip(sites, assignments):
                word[i] = v
        yield tuple(word)


def groups_of(word):
    group_map = defaultdict(list)
    for i, a in enumerate(word):
        group_map[abs(a)].append(i)
    return tuple(group_map.items())


def allowed_rounding(guide, word, half):
    states = {0: (0, ())}
    for a, f in zip(guide, word):
        next_states = {}
        for u in {a // 2, (a + 1) // 2}:
            for e, (d, prefix) in states.items():
                left = e + u * u
                right = d + (u - f) ** 2
                if (
                    left <= half
                    and right <= half
                    and (left not in next_states or right < next_states[left][0])
                ):
                    next_states[left] = (right, (*prefix, u))
        states = next_states
    return next(iter(states.values()))[1] if states else None


def guide_profiles(guide, groups, half, grade):
    local = tuple(local_profiles(len(sites), grade) for _, sites in groups)
    phases = tuple(1 if a >= 0 else -1 for a in guide)

    def distribute(j, remaining, pattern):
        if j == len(local):
            if remaining == 0:
                physical = [0] * len(guide)
                for vals, (_, sites) in zip(pattern, groups):
                    for i, x in zip(sites, vals):
                        physical[i] = x * phases[i]
                if allowed_rounding(guide, physical, half) is not None:
                    yield pattern
            return
        for cost, _, vals in local[j]:
            if cost <= remaining:
                yield from distribute(j + 1, remaining - cost, (*pattern, vals))

    return tuple(distribute(0, grade, ()))


def arithmetic_scales(p, powers, pairs):
    return sorted(
        {(p // 2) * pow((powers[i] - powers[j]) % p, -1, p) % p for i, j in pairs}
    )


def gap_search(p, powers, key, groups, phases, patterns, scales, small_list):
    profiled = [
        (values, tuple(v[::-1] for v in values), prod(multiplicity(v) for v in values))
        for values in patterns
    ]
    views = wraps = counted = read = 0
    block_cache = {}
    native_cache = {}
    best = None
    found = set()
    for t in scales:
        row = tuple(t * w * sign % p for w, sign in zip(powers, phases))
        residue = t * key % p
        for orders in product(*(group_orders(row, p, sites) for _, sites in groups)):
            views += 1
            sorted_gaps = sorted(h for _, _, _, gaps in orders for h in gaps)
            if len(sorted_gaps) < 3:
                continue
            threshold = sum(sorted_gaps[:3])
            peak_gap = sorted_gaps[-1]
            for values, inverted, full_size in profiled:
                if full_size < 1000:
                    continue
                lo = sum(dot(w, vs) for (_, _, w, _), vs in zip(orders, inverted))
                hi = sum(dot(w, vs) for (_, _, w, _), vs in zip(orders, values))
                lower = range(
                    lo + 1 + (residue - lo - 1) % p, min(hi + 1, lo + threshold), p
                )
                upper = range(
                    hi - 1 - (hi - 1 - residue) % p, max(lo - 1, hi - threshold), -p
                )
                for oriented, edge, targets in (
                    (inverted, lo, lower),
                    (values, hi, upper),
                ):
                    for target in targets:
                        wraps += 1
                        slack = abs(target - edge)
                        if slack >= peak_gap:
                            continue
                        narrowed = gap_blocks(orders, oriented, slack, small_list)
                        if narrowed is None:
                            continue
                        counted += 1
                        width, blocks = narrowed
                        header = tuple(
                            sorted(
                                (tuple(sorted(sites)), tuple(sorted(vals)))
                                for sites, vals in blocks
                            )
                        )
                        if header not in block_cache:
                            exact = []
                            for normalized in candidates(header, len(powers)):
                                read += 1
                                word = tuple(v * a for v, a in zip(normalized, phases))
                                if word not in native_cache:
                                    native_cache[word] = dot(powers, word) % p == key
                                if native_cache[word]:
                                    exact.append((normalized, word))
                            block_cache[header] = tuple(exact)
                        for normalized, word in block_cache[header]:
                            raw = sum(
                                sum(a * normalized[i] for i, a in zip(sites, weights))
                                for _, sites, weights, _ in orders
                            )
                            if raw == target:
                                found.add(word)
                                near = sum(
                                    sum(sorted_gaps[:i]) <= slack for i in (1, 2)
                                )
                                record = (
                                    width,
                                    near,
                                    t,
                                    tuple(c for c, _, _, _ in orders),
                                    slack,
                                    full_size,
                                )
                                if best is None or record < best:
                                    best = record
    print(
        f"{len(patterns)} profiles, {len(scales)} multipliers, {views} rotated orders"
    )
    print(
        f"{wraps} small-gap raw wraps, {counted} narrowed arms, {len(block_cache)} distinct block families"
    )
    print(
        f"{read} listed assignments, {len(native_cache)} distinct prime verifications"
    )
    print(f"original native outcomes {len(found)}; best contraction {best}")
    return found, best


def main():
    n, p, omega = 16, 4166689, 3129791
    powers = tuple(pow(omega, i, p) for i in range(n))
    rows = native_rows(p, powers)
    incumbent = min(map(energy, rows))
    grade, half = incumbent - 1, incumbent // 2
    guides = sorted(
        {min(signed_rotations(g)) for g in rows if energy(g) <= incumbent + 1}
    )
    # This is the previously identified diagnostic guide. Neither profile
    # search uses an earlier native word or signed-bucket query.
    guide = guides[3]
    anchor = min(signed_rotations(endpoint(tuple(signed_rotations(guide))[1], 0)))
    assert energy(anchor) <= half
    anchor_groups = groups_of(anchor)
    anchor_phases = tuple(1 if a >= 0 else -1 for a in anchor)
    anchor_patterns = tuple(profiles(anchor, anchor_groups, half, grade))
    anchor_scales = arithmetic_scales(
        p, powers, ((i, j) for i in range(n) for j in range(i))
    )
    print("Named anchor control")
    companions, best_anchor = gap_search(
        p,
        powers,
        dot(anchor, powers) % p,
        anchor_groups,
        anchor_phases,
        anchor_patterns,
        anchor_scales,
        32,
    )
    found_anchor = {subtract(anchor, y) for y in companions if energy(y) <= half}
    assert best_anchor[0] <= 16 and best_anchor[-1] == 59400

    print("Guide control with no named anchor")
    guide_groups = groups_of(guide)
    guide_phases = tuple(1 if a >= 0 else -1 for a in guide)
    guide_patterns = guide_profiles(guide, guide_groups, half, grade)
    pairs = ((i, j) for _, group in guide_groups for i in group for j in group if j < i)
    guide_scales = arithmetic_scales(p, powers, pairs)
    found_guide, best_guide = gap_search(
        p,
        powers,
        0,
        guide_groups,
        guide_phases,
        guide_patterns,
        guide_scales,
        8,
    )
    assert best_guide[0] <= 6 and best_guide[-1] == 88200

    original = set(SplitBall(p, powers, grade).fiber(0, grade)) - {(0,) * n}
    assert len(original) == 32 and {energy(f) for f in original} == {14}
    assert found_anchor and found_anchor <= original
    assert found_guide and found_guide <= original
    assert all(allowed_rounding(guide, f, half) is not None for f in found_guide)


if __name__ == "__main__":
    main()
