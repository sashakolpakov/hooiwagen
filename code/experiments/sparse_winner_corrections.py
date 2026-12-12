"""Exact rank-one checks for SPARSE_WINNER_CORRECTIONS.md (standard Python)."""

from itertools import combinations, product


def rotate(x, j):
    return tuple(-a for a in x[-j:]) + x[:-j] if j else x


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def roots(n):
    for i, j in combinations(range(n), 2):
        for s, t in product((1, -1), repeat=2):
            x = [0] * n
            x[i], x[j] = s, t
            yield tuple(x)


def run(n):
    m = n // 2 - 1
    scale = 1 << (n * n)
    a = tuple(range(m, 0, -1))
    root_rows = []
    for x in roots(n):
        c = tuple(dot(x, rotate(x, j)) for j in range(1, m + 1))
        root_rows.append((x, c, 2 * scale - 2 * dot(a, c), 10 - 2 * c[0]))

    # Every other nonzero even-sum word has squared coefficient length at least four.
    minimum = min(row[2] for row in root_rows)
    assert 4 * (scale - 2 * sum(a)) * 4 > 5 * minimum
    assert 4 * max(row[2] for row in root_rows) <= 5 * minimum
    low = {row[0] for row in root_rows if row[2] == minimum}
    new_minimum = min(row[3] for row in root_rows)
    assert 3 * 4 > new_minimum
    assert {row[0] for row in root_rows if row[3] == new_minimum} == low

    profiles = {row[1] for row in root_rows}
    assert len(profiles) == 2 * m + 1
    target = next(row[1] for row in root_rows if row[2] == minimum)
    def mix(c):
        total = sum(c)
        return (total,) + tuple(total - cj for cj in c[1:])

    forced = set()
    for c in profiles - {target}:
        distinct = [i for i, (x, y) in enumerate(zip(mix(target), mix(c))) if x != y]
        if len(distinct) == 1:
            forced.add(distinct[0])
    assert forced == set(range(1, m))
    assert all(sum(mix(target)[1:]) > sum(mix(c)[1:]) for c in profiles - {target})

    # For the raw-pair test use the same construction with lag 2 the true winner.
    # Each measured raw entry is 2<v_i,v_j> plus/minus the quantity below.
    v = [tuple(4 + (i == j) for j in range(n)) for i in range(n)]
    checks = 0
    least_separation = None
    for i in range(n):
        for j in range(i, n):
            def lag(h):
                return dot(v[i], rotate(v[j], h)) + dot(rotate(v[i], h), v[j])
            left, target_entry = lag(1), lag(2)
            separation = left - abs(target_entry)
            assert separation > 0
            if least_separation is None or separation < least_separation:
                least_separation = separation
            checks += 1

    print(f'n={n} near_words={len(root_rows)} profiles={len(profiles)} winners={len(low)} '
          f'one_lag_min={new_minimum} residual_support={m} mixed_support={len(forced)} '
          f'raw_entries_straddled={checks} raw_least_margin={least_separation}')


if __name__ == '__main__':
    for degree in (8, 16, 32):
        run(degree)
