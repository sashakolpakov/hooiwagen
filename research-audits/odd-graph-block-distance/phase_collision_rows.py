"""Complete anchored support recovery, including canceled lags, in a dyadic field."""

from collections import defaultdict
from itertools import combinations, product

from flint import fmpz_mat


def row_bank(n, s, visible):
    dimension = s - 1
    basis = [(0,) * dimension] + [
        tuple(int(i == j) for j in range(dimension)) for i in range(dimension)
    ]
    differences = [tuple(x-y for x, y in zip(a, b)) for a in basis for b in basis if a != b]
    rows = defaultdict(set)

    def add(row, rhs):
        leading = next((a for a in row if a), 0)
        if leading:
            sign = 1 if leading > 0 else -1
            rows[tuple(sign*a for a in row)].add((sign*rhs) % n)

    for row in differences:
        for d in visible:
            add(row, d)
    for a, b in combinations(differences, 2):
        add(tuple(x-y for x, y in zip(a, b)), 0)
    return sorted((row, sorted(rhs)) for row, rhs in rows.items())


def binary_lift_table(matrix):
    """The small coefficient dimension allows an exact 2-adic solver."""
    result = defaultdict(list)
    for bits in product((0, 1), repeat=len(matrix)):
        result[tuple(sum(a*b for a, b in zip(row, bits)) % 2 for row in matrix)].append(bits)
    return result


def solve_mod_power_of_two(matrix, rhs, n, next_bits):
    solutions = [(0,) * len(matrix)]
    modulus = 1
    while modulus < n and solutions:
        lifted = []
        for x in solutions:
            residual = [b - sum(a*v for a, v in zip(row, x)) for row, b in zip(matrix, rhs)]
            assert all(r % modulus == 0 for r in residual)
            digits = tuple((r // modulus) % 2 for r in residual)
            for delta in next_bits.get(digits, ()):
                lifted.append(tuple(v + modulus*bit for v, bit in zip(x, delta)))
        solutions = lifted
        modulus *= 2
    return solutions


def anchored_supports(n, visible, size):
    """List every realizable support with a named nonzero coefficient at site zero.

    Extra supports are possible. Full coefficient/autocorrelation tests follow.
    """
    if n < 2 or n & (n-1) or size < 1 or size > n:
        raise ValueError("expected a dyadic degree and valid support size")
    if len(visible) > size*(size-1):
        return
    if size == 1:
        if not visible:
            yield (0,)
        return
    seen = set()
    for equations in combinations(row_bank(n, size, visible), size-1):
        matrix = [row for row, _ in equations]
        if fmpz_mat(matrix).det() == 0:
            continue
        table = binary_lift_table(matrix)
        for rhs in product(*(r for _, r in equations)):
            for x in solve_mod_power_of_two(matrix, rhs, n, table):
                if 0 in x or any(a >= b for a, b in zip(x, x[1:])):
                    continue
                support = (0,) + x
                if support not in seen:
                    seen.add(support)
                    yield support


def self_test():
    """Compare all sparse signed words at n=4 and explicitly exercise an erased lag."""
    import numpy as np
    from phase_division import recover_axis

    checked = 0
    requests = {}
    for word in product((-1, 0, 1), repeat=4):
        if not word[0] or sum(v*v for v in word) > 3:
            continue
        support = tuple(i for i, a in enumerate(word) if a)
        h = [0]*4
        for i in support:
            for j in support:
                h[(i-j) % 4] += word[i]*word[j]*(1 if i >= j else -1)
        visible = tuple(i for i in range(1, 4) if h[i])
        key = (visible, len(support))
        if key not in requests:
            requests[key] = set(anchored_supports(4, visible, len(support)))
        assert support in requests[key]
        checked += 1
    n = 16
    cycle = np.roll(np.eye(n, dtype=np.int64), 1, axis=0)
    cycle[0, -1] = -1
    marking = np.kron(np.eye(2, dtype=np.int64), cycle)
    gram = np.eye(2*n, dtype=np.int64)
    z = np.zeros(2*n, dtype=np.int64)
    z[0] = z[n//2] = 1
    visible_only = recover_axis(gram, marking, z, axis_energy=1)
    recovered = recover_axis(gram, marking, z, axis_energy=1, complete=True)
    assert visible_only["axis"] is None and recovered["axis"] is not None
    assert recovered["nonzero_half_lags"] == [] and recovered["orbit_gram_entries_checked"] == n*n
    print(f"Degree-four signed words checked: {checked}; distinct support queries: {len(requests)}.")
    print(f"Degree-16 fully canceled lag: visible-only missed, complete recovered {recovered['factor']}.")


if __name__ == "__main__":
    self_test()
