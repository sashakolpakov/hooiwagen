"""Prime-aware AP feasibility cuts on the two sides of each physical edge."""

from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import dataclass
from math import gcd, isqrt

from balanced_overshoot_probe import integer_ball, length
from congruence_dither_anchors import native_rows


@dataclass(frozen=True)
class ProgressionHull:
    low: int
    high: int
    stride: int = 0

    def shifted(self, offset):
        return ProgressionHull(self.low + offset, self.high + offset, self.stride)

    def merged(self, other):
        return ProgressionHull(
            min(self.low, other.low),
            max(self.high, other.high),
            gcd(self.stride, other.stride, self.low - other.low),
        )


def accumulate(bucket, key, hull):
    old = bucket.get(key)
    bucket[key] = hull if old is None else old.merged(hull)


def meets_sum(left, right, target, modulus, use_hull):
    low = max(left.low, target - right.high)
    high = min(left.high, target - right.low)
    if low > high:
        return False
    a = left.stride if use_hull else modulus
    b = right.stride if use_hull else modulus
    x = left.low
    y = target - right.low
    if a == 0:
        return b == 0 or (x - y) % b == 0
    if b == 0:
        return (y - x) % a == 0
    common = gcd(a, b)
    if (y - x) % common:
        return False
    quotient = b // common
    correction = (
        0
        if quotient == 1
        else ((y - x) // common) * pow(a // common, -1, quotient) % quotient
    )
    first = x + a * correction
    step = a * quotient
    return low + (first - low) % step <= high


def floor_sum(count, modulus, multiplier, offset):
    shift_a, multiplier = divmod(multiplier, modulus)
    shift_b, offset = divmod(offset, modulus)
    total = shift_a * count * (count - 1) // 2 + shift_b * count
    while True:
        quotient, multiplier = divmod(multiplier, modulus)
        total += quotient * count * (count - 1) // 2
        quotient, offset = divmod(offset, modulus)
        total += quotient * count
        top = multiplier * count + offset
        if top < modulus:
            return total
        count, offset = divmod(top, modulus)
        modulus, multiplier = multiplier, modulus


def project_hull(hull, prime, stride=None):
    stride = hull.stride if stride is None else stride
    if stride % prime == 0:
        return hull.low % prime, 0, 1
    return (
        hull.low % prime,
        stride % prime,
        min((hull.high - hull.low) // stride + 1, prime),
    )


def common_key_count(left, right, target, prime, stop=None):
    left_origin, left_step, left_length = left
    right_origin, right_step, right_length = right
    count = left_length if stop is None else stop
    desired = (target - left_origin - right_origin) % prime
    if right_step == 0:
        if left_step == 0:
            return int(count > 0 and not desired)
        position = desired * pow(left_step, -1, prime) % prime
        return int(position < count)
    inverse = pow(right_step, -1, prime)
    multiplier = -left_step * inverse % prime
    offset = desired * inverse % prime
    return floor_sum(count, prime, -multiplier, right_length - 1 - offset) - floor_sum(
        count, prime, -multiplier, -1 - offset
    )


def common_keys(left, right, target, prime, cap):
    count = common_key_count(left, right, target, prime)
    if count > cap:
        return None
    origin, stride, length = left
    keys = []
    for rank in range(1, count + 1):
        low, high = 1, length
        while low < high:
            center = (low + high) // 2
            if common_key_count(left, right, target, prime, center) >= rank:
                high = center
            else:
                low = center + 1
        keys.append((origin + (low - 1) * stride) % prime)
    return keys


def midpoint_images(layers, prime, weights, multiplier, modulus, actual_strides):
    raw = tuple(
        (multiplier * weight + prime // 2) % prime - prime // 2 for weight in weights
    )
    left, updates_left = hull_tables(layers, raw, modulus, False)
    right, updates_right = hull_tables(layers, raw, modulus, True)
    middle = len(layers) // 2
    images = []
    for vertex, incoming in left[middle].items():
        for prefix in incoming.values():
            left_image = project_hull(
                prefix, prime, None if actual_strides else modulus
            )
            for suffix in right[middle].get(vertex, {}).values():
                right_image = project_hull(
                    suffix, prime, None if actual_strides else modulus
                )
                images.append((vertex, left_image, right_image))
    return images, updates_left + updates_right


def midpoint_shadow(layers, prime, weights, multiplier, modulus, actual_strides):
    images, updates = midpoint_images(
        layers, prime, weights, multiplier, modulus, actual_strides
    )
    count = sum(common_key_count(left, right, 0, prime) for _, left, right in images)
    return count, len(images), updates


def midpoint_entries(layers, prime, weights, multiplier, modulus, cap):
    images, updates = midpoint_images(layers, prime, weights, multiplier, modulus, True)
    entries = set()
    inverse = pow(multiplier, -1, prime)
    for vertex, left, right in images:
        matches = common_keys(left, right, 0, prime, cap)
        if matches is None:
            return None
        entries.update((vertex, residue * inverse % prime) for residue in matches)
        if len(entries) > cap:
            return None
    return entries, len(images), updates


def large_progression_replay():
    prime = (1 << 61) - 1
    u, v = 1 << 50, 1 << 49
    left, right = (0, 3, u), (0, 1, v)
    assert common_key_count(left, right, 3 * u - 3, prime) == (v - 1) // 3 + 1
    assert common_keys(left, right, 3 * u - 3, prime, 32) is None
    assert common_keys(left, right, 0, prime, 1) == [0]
    print(
        f"{prime.bit_length()}-bit progression count and singleton unranking verified"
    )


def physical_edges(n, grade, left_cap, right_cap):
    current = {(0, 0)}
    result = []
    for i in range(n):
        following = set()
        edges = []
        digits = (
            range(1, 1 + isqrt(grade))
            if i == 0
            else range(-isqrt(grade), isqrt(grade) + 1)
        )
        for source in current:
            for digit in digits:
                a = source[0] + (digit * digit if i < n // 2 else 0)
                b = source[1] + (digit * digit if i >= n // 2 else 0)
                if a <= left_cap and b <= right_cap and a + b <= grade:
                    target = (a, b)
                    edges.append((source, target, digit))
                    following.add(target)
        result.append(edges)
        current = following
    return trim(result, grade)


def trim(layers, grade):
    live = {target for _, target, _ in layers[-1] if sum(target) == grade}
    result = [[] for _ in layers]
    for i in range(len(layers) - 1, -1, -1):
        result[i] = [edge for edge in layers[i] if edge[1] in live]
        live = {source for source, _, _ in result[i]}
    live = {(0, 0)}
    for i, edges in enumerate(result):
        result[i] = [edge for edge in edges if edge[0] in live]
        live = {target for _, target, _ in result[i]}
    return result


def path_count(layers):
    counts = {(0, 0): 1}
    for edges in layers:
        following = defaultdict(int)
        for source, target, _ in edges:
            following[target] += counts.get(source, 0)
        counts = following
    return sum(counts.values())


def hull_tables(layers, raw, modulus, backwards):
    n = len(layers)
    order = range(n - 1, -1, -1) if backwards else range(n)
    end = {target for _, target, _ in layers[-1]} if backwards else {(0, 0)}
    result = [None] * (n + 1)
    result[n if backwards else 0] = {
        vertex: {0: ProgressionHull(0, 0)} for vertex in end
    }
    work = 0
    for i in order:
        old = result[i + 1 if backwards else i]
        new = defaultdict(dict)
        for left, right, digit in layers[i]:
            source, target = (right, left) if backwards else (left, right)
            offset = raw[i] * digit
            for residue, hull in old.get(source, {}).items():
                work += 1
                key = (residue + offset) % modulus
                accumulate(new[target], key, hull.shifted(offset))
        result[i if backwards else i + 1] = new
    return result, work


def prune_bank(layers, prime, weights, multiplier, modulus, grade, use_hull):
    raw = tuple(
        (multiplier * weight + prime // 2) % prime - prime // 2 for weight in weights
    )
    bound = max(map(abs, raw)) * min(grade, isqrt(len(weights) * grade)) // prime
    carries = tuple(k * prime for k in range(-bound, bound + 1))
    left, l_updates = hull_tables(layers, raw, modulus, False)
    right, r_updates = hull_tables(layers, raw, modulus, True)
    tests = 0
    surviving = []
    for i, edges in enumerate(layers):
        kept = []
        for source, target, digit in edges:
            offset = raw[i] * digit
            earlier = left[i].get(source, {})
            later = right[i + 1].get(target, {})
            okay = False
            for total in carries:
                for residue, prefix in earlier.items():
                    tests += 1
                    suffix = later.get((total - offset - residue) % modulus)
                    if suffix is not None and meets_sum(
                        prefix, suffix, total - offset, modulus, use_hull
                    ):
                        okay = True
                        break
                if okay:
                    break
            if okay:
                kept.append((source, target, digit))
        surviving.append(kept)
    return trim(surviving, grade), (l_updates + r_updates, tests)


def words_from_graph(layers):
    outgoing = []
    for edges in layers:
        by_source = defaultdict(list)
        for source, target, digit in edges:
            by_source[source].append((target, digit))
        outgoing.append(by_source)

    def visit(i, state, word):
        if i == len(layers):
            yield word
            return
        for target, digit in outgoing[i][state]:
            yield from visit(i + 1, target, (*word, digit))

    return visit(0, (0, 0), ())


def edge_count(layers):
    return sum(map(len, layers))


def choose_banks(n, prime, root, grade, left_cap, right_cap, use_hull):
    weights = tuple(pow(root, i, prime) for i in range(n))
    layers = physical_edges(n, grade, left_cap, right_cap)
    probes = sorted({1, 2, 3, *weights})
    moduli = (1, 3, 5, 7, 11)
    stats = [0, 0, 0]
    history = []
    for _ in range(8):
        previous = (path_count(layers), edge_count(layers))
        if previous[0] <= 32:
            break
        best = previous
        selected = None
        for t in probes:
            for m in moduli:
                candidate, (updates, tests) = prune_bank(
                    layers, prime, weights, t, m, grade, use_hull
                )
                stats[0] += 1
                stats[1] += updates
                stats[2] += tests
                measure = (path_count(candidate), edge_count(candidate))
                if measure < best:
                    best = measure
                    selected = (t, m, candidate)
        if selected is None:
            break
        t, m, layers = selected
        history.append((t, m, *best))
    return layers, history, stats


def progressive_schedule(layers, prime, weights, grade, menu, use_hull, cutoff):
    current = path_count(layers)
    history = []
    bank_calls = updates = tests = other_arcs = 0
    for multiplier, modulus in menu:
        candidate, (hull_updates, crt_tests) = prune_bank(
            layers, prime, weights, multiplier, modulus, grade, use_hull
        )
        bank_calls += 1
        updates += hull_updates
        tests += crt_tests
        other_arcs += 3 * edge_count(layers) + edge_count(candidate)
        count = path_count(candidate)
        if 2 * count <= current:
            layers = candidate
            current = count
            history.append((multiplier, modulus, count))
        if current <= cutoff:
            break
    return layers, history, (bank_calls, updates, tests, other_arcs)


def native_count(layers, weights, prime):
    records = {((0, 0), 0): 1}
    updates = 0
    for i, edges in enumerate(layers):
        outgoing = defaultdict(list)
        for source, target, digit in edges:
            outgoing[source].append((target, digit * weights[i]))
        later = defaultdict(int)
        for (source, residue), count in records.items():
            for target, delta in outgoing[source]:
                later[target, (residue + delta) % prime] += count
                updates += 1
        records = later
    return sum(count for (_, residue), count in records.items() if not residue), updates


def is_native(word, weights, prime):
    return sum(a * b for a, b in zip(weights, word)) % prime == 0


def split_chart_replay(audit_all_banks):
    n, prime, root, grade = 8, 3217, 279, 11
    weights = tuple(pow(root, i, prime) for i in range(n))
    original = physical_edges(n, grade, 6, 6)
    menu = [(2, modulus) for modulus in (1, 3, 5, 7, 11)]
    for use_hull in (False, True):
        layers, history, stats = progressive_schedule(
            original, prime, weights, grade, menu, use_hull, 32
        )
        residual = path_count(layers)
        print(
            f"split chart stride={use_hull} history={history} residual={residual} cost={stats}"
        )
        if use_hull:
            assert history == [(2, 5, 1352), (2, 7, 372), (2, 11, 29)]
            assert stats[:3] == (5, 2811, 6563)
            observed = {
                word
                for word in words_from_graph(layers)
                if is_native(word, weights, prime)
            }
            assert len(observed) == 2
            assert midpoint_shadow(original, prime, weights, 2, 11, False) == (
                2124,
                209,
                1365,
            )
            assert midpoint_shadow(original, prime, weights, 2, 11, True) == (
                135,
                209,
                1365,
            )
            assert midpoint_shadow(layers, prime, weights, 2, 11, True) == (2, 21, 161)
            entries, probes, updates = midpoint_entries(
                layers, prime, weights, 2, 11, 2
            )
            expected = {
                (
                    (length(word[: n // 2]), 0),
                    sum(a * b for a, b in zip(weights, word[: n // 2])) % prime,
                )
                for word in observed
            }
            assert entries == expected and len(entries) == 2
            print(
                f"midpoint entries={sorted(entries)} bit-price cells/updates={probes}/{updates}"
            )
        else:
            assert not history and residual == 2880

    direct_count, direct_updates = native_count(original, weights, prime)
    assert direct_count == 2
    print(f"direct native table on split chart updates={direct_updates}")
    if audit_all_banks:
        for use_hull in (False, True):
            layers, history, stats = choose_banks(n, prime, root, grade, 6, 6, use_hull)
            print(
                f"all-menu stride={use_hull} history={history} cost={stats}", flush=True
            )
            recovered = {
                word
                for word in words_from_graph(layers)
                if is_native(word, weights, prime)
            }
            assert recovered == observed


def whole_minimum_replay(prime, root, expected_residuals):
    n = 8
    weights = tuple(pow(root, i, prime) for i in range(n))
    assert pow(root, n, prime) == prime - 1
    incumbent = min(map(length, native_rows(prime, weights)))
    menu = [(t, m) for t in (1, 2, *weights[1:]) for m in (1, 3, 5, 7, 11, 17)]
    verified = set()
    reached = []
    totals = [0, 0, 0, 0, 0, 0]
    for grade in range(1, incumbent + 1):
        original = physical_edges(n, grade, grade, grade)
        layers, _, stats = progressive_schedule(
            original, prime, weights, grade, menu, True, 32
        )
        residual = path_count(layers)
        assert residual <= 32
        reached.append(residual)
        verified = {
            word for word in words_from_graph(layers) if is_native(word, weights, prime)
        }
        reference_count, direct_updates = native_count(original, weights, prime)
        assert reference_count == len(verified)
        totals = [a + b for a, b in zip(totals, (*stats, residual, direct_updates))]
        if verified:
            break
    assert tuple(reached) == expected_residuals and verified
    audit = {
        word
        for word, e in integer_ball(n, incumbent)
        if e and word[0] > 0 and is_native(word, weights, prime)
    }
    assert verified == {word for word in audit if length(word) == grade}
    assert min(map(length, audit)) == grade
    print(
        f"p={prime} native minimum={grade}, oriented minima={len(verified)}, "
        f"residuals={reached}; [banks, hull updates, CRT tests, other arc bound, "
        f"literal checks, direct p-table updates]={totals}"
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all-banks", action="store_true")
    large_progression_replay()
    split_chart_replay(parser.parse_args().all_banks)
    whole_minimum_replay(3217, 279, (0, 0, 4, 0, 0, 0, 0, 0, 2, 0, 29))
    whole_minimum_replay(337, 191, (0, 0, 8, 0, 0, 3))
