"""Compare orthogonal overshoot against every direct radius-one split probe."""

from collections import defaultdict
from math import isqrt

from balanced_overshoot_probe import difference, integer_ball, length


def first_neighbors(anchor, pivot, cap):
    yield anchor
    for site in range(pivot):
        for sign in (-1, 1):
            word = anchor[:site] + (anchor[site] + sign,) + anchor[site + 1 :]
            if length(word) <= cap:
                yield word


def is_shared_split(x, v, pivot, cap):
    return (
        x[pivot] * v[pivot] < 0
        and any(x[:pivot])
        and any(v[pivot + 1 :])
        and length(difference(x, v)) <= cap
    )


def replay(n, prime, root, half_cap):
    assert pow(root, n, prime) == prime - 1
    powers = [pow(root, j, prime) for j in range(n)]
    full_cap = 2 * half_cap
    displaced_cap = half_cap + 1
    unrestricted_cap = displaced_cap + 2 * isqrt(half_cap)
    assert unrestricted_cap <= full_cap

    def key(word):
        return sum(a * b for a, b in zip(word, powers)) % prime

    by_key = defaultdict(list)
    minimum = full_cap + 1
    for word, grade in integer_ball(n, full_cap):
        native_key = key(word)
        if native_key == 0 and grade:
            minimum = min(minimum, grade)
        if grade <= unrestricted_cap:
            by_key[native_key].append((word, grade))

    probes = 0
    best = None
    for pivot in range(1, n - 1):
        for digit in range(-isqrt(half_cap), isqrt(half_cap) + 1):
            if not digit:
                continue
            for prefix, _ in integer_ball(pivot, half_cap - digit * digit):
                anchor = prefix + (digit,) + (0,) * (n - pivot - 1)
                fiber = by_key[key(anchor)]
                ordinary = [word for word, grade in fiber if grade <= half_cap]
                if ordinary != [anchor]:
                    continue
                probes += 1
                small = [word for word, grade in fiber if grade <= displaced_cap]

                direct = {
                    difference(x, v)
                    for x in first_neighbors(anchor, pivot, half_cap)
                    for v, grade in by_key[key(x)]
                    if grade <= half_cap
                    and not any(v[:pivot])
                    and is_shared_split(x, v, pivot, full_cap)
                }
                transported = set()
                for y in small:
                    if length(y[:pivot]) > 1:
                        continue
                    x = difference(anchor, y[:pivot] + (0,) * (n - pivot))
                    v = (0,) * pivot + y[pivot:]
                    if length(x) > half_cap or length(v) > half_cap:
                        continue
                    assert length(y) == length(v) + length(difference(x, anchor))
                    if is_shared_split(x, v, pivot, full_cap):
                        f = difference(anchor, y)
                        assert f == difference(x, v) and key(f) == 0
                        transported.add(f)
                        item = (length(f), pivot, anchor, y, f, len(small), len(fiber))
                        if best is None or item < best:
                            best = item
                assert direct == transported

    assert best is not None and best[0] == minimum == 11
    _, pivot, anchor, y, shortest, count, old_count = best
    assert count < old_count
    print(f"{probes} singleton anchors checked against all their eligible direct pairs")
    print(f"pivot {pivot}, anchor {anchor}, transported antipode {y}")
    print(
        f"named fiber at caps {half_cap}, {displaced_cap}, {unrestricted_cap}: "
        f"{1}, {count}, {old_count} points"
    )
    print(f"recovered {shortest} with independently verified minimum {minimum}")


if __name__ == "__main__":
    replay(8, 3217, 279, 6)
