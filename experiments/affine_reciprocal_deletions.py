"""Recover a native word after a physical pin, by joining two reflection equations."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt


def signed_coefficient(word, index):
    n = len(word)
    j = index % (2 * n)
    return word[j % n] if j < n else -word[j % n]


def reflect(word, axis):
    return tuple(signed_coefficient(word, axis - j) for j in range(len(word)))


def rotate(word, step):
    return tuple(signed_coefficient(word, j - step) for j in range(len(word)))


def difference(left, right):
    return tuple(x - y for x, y in zip(left, right))


def evaluation(word, powers, prime):
    return sum(a * b for a, b in zip(word, powers)) % prime


def join_reflections(axis, defect, other_axis, other_defect, cap):
    n = len(defect)
    step = (axis - other_axis) % (2 * n)
    cycles = gcd(n, step)
    length = n // cycles
    rhs = tuple(a + b for a, b in zip(defect, reflect(other_defect, axis)))
    word = [0] * n
    energy = 0
    for start in range(cycles):
        twice_initial = sum(
            signed_coefficient(rhs, start - i * step) for i in range(length)
        )
        if twice_initial % 2:
            return None
        value = twice_initial // 2
        site = start
        for _ in range(length):
            word[site] = value
            energy += value * value
            if energy > cap:
                return None
            to = (site + step) % (2 * n)
            site = to % n
            value = rhs[site] + (value if to < n else -value)
    if energy == 0:
        return None
    word = tuple(word)
    if (
        difference(word, reflect(word, axis)) != defect
        or difference(word, reflect(word, other_axis)) != other_defect
    ):
        raise AssertionError("incompatible reflection equations")
    return word


def chart_index(n, p, powers, pin_budget, span):
    period = 2 * n
    index = defaultdict(dict)
    raw = 0
    for size in range(1, pin_budget + 1):
        for gaps in combinations(range(1, span + 1), size - 1):
            for start in range(period):
                sites = tuple((start + gap) % period for gap in (0,) + gaps)
                physical = {j % n for j in sites}
                if 0 in physical or len(physical) != size:
                    continue
                pin = [0] * n
                for j in sites:
                    pin[j % n] = 1 if j < n else -1
                for axis in range(period):
                    raw += 1
                    defect = difference(pin, reflect(pin, axis))
                    key = (
                        (-1 - evaluation(defect, powers, p))
                        * powers[-axis % period]
                        % p
                    )
                    index[key].setdefault((axis, defect), []).append(sites)
    return raw, index


def fits_deletion(residual, templates):
    for sites in templates:
        if all(signed_coefficient(residual, j) >= 1 for j in sites):
            return sites
    return None


def select(n, p, omega, cap, pin_budget, span):
    powers = [pow(omega, j, p) for j in range(2 * n)]
    assert powers[n] == p - 1
    raw, index = chart_index(n, p, powers, pin_budget, span)
    counts = Counter()
    outputs = {}
    for key, records in index.items():
        for (axis, defect), (other_axis, other_defect) in combinations(records, 2):
            if axis == other_axis:
                continue
            counts["transverse pairs"] += 1
            residual = join_reflections(axis, defect, other_axis, other_defect, cap - 1)
            if residual is None:
                continue
            counts["integral through residual cap"] += 1
            if residual[0] or evaluation(residual, powers, p) != p - 1:
                continue
            left = fits_deletion(residual, records[axis, defect])
            right = fits_deletion(residual, records[other_axis, other_defect])
            if left is None or right is None:
                continue
            word = (1,) + residual[1:]
            assert evaluation(word, powers, p) == 0
            outputs[word] = (key, axis, left, other_axis, right)
    print(
        f"raw charts {raw}, distinct {sum(map(len, index.values()))}, keys {len(index)}"
    )
    print(dict(counts), f"pinned physical outputs {len(outputs)}")
    for word, certificate in outputs.items():
        print("word", word, "key/axes/deletions", certificate)
    return outputs


def grade_catalog(powers, p, cap):
    records = [defaultdict(list) for _ in range(cap + 1)]

    def visit(i, cost, residue, word):
        if i == len(powers):
            records[cost][residue].append(tuple(word))
            return
        limit = isqrt(cap - cost)
        for digit in range(-limit, limit + 1):
            word.append(digit)
            visit(i + 1, cost + digit * digit, (residue + digit * powers[i]) % p, word)
            word.pop()

    visit(0, 0, 0, [])
    return records


def independent_shell(n, p, omega, cap):
    powers = [pow(omega, i, p) for i in range(n)]
    half = n // 2
    left = grade_catalog(powers[:half], p, cap)
    right = grade_catalog(powers[half:], p, cap)
    shell = defaultdict(set)
    probes = 0
    for a, left_table in enumerate(left):
        for b, right_table in enumerate(right[: cap + 1 - a]):
            for key, left_words in left_table.items():
                probes += 1
                for v in right_table.get((-key) % p, ()):
                    for u in left_words:
                        shell[a + b].add(u + v)
    print(
        "independent half sizes",
        [
            sum(len(words) for table in side for words in table.values())
            for side in (left, right)
        ],
        "label lookups",
        probes,
    )
    print("independent nonzero grades", [len(shell[e]) for e in range(1, cap + 1)])
    return shell


if __name__ == "__main__":
    n, p, omega, cap = 16, 99713, 43978, 8
    outputs = select(n, p, omega, cap, 2, 8)
    assert len(outputs) == 1
    orbit = {rotate(next(iter(outputs)), j) for j in range(2 * n)}
    shell = independent_shell(n, p, omega, cap)
    assert all(not shell[e] for e in range(1, cap))
    assert shell[cap] == orbit and len(orbit) == 2 * n
