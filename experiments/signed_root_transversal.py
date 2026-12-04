"""Check the signed-root affine transversal directly in supplied integer bases.

Run from the repository root with python-flint:
    python experiments/signed_root_transversal.py
"""

import json
from itertools import combinations, product

from flint import fmpz_mat

from folded_anchor_windows import energy, first_in_ball, native_basis, reduce_rows


def identity(size):
    return fmpz_mat([[int(i == j) for j in range(size)] for i in range(size)])


def action(degree, rank):
    size = degree * rank
    result = fmpz_mat(size, size)
    for j in range(size):
        if j % degree == degree - 1:
            result[j - degree + 1, j] = -1
        else:
            result[j + 1, j] = 1
    return result


def column(word):
    return fmpz_mat([list(word)]).transpose()


def values(vector):
    return tuple(map(int, vector.entries()))


def integral(matrix):
    assert all(x.denominator == 1 for x in matrix.entries())
    return fmpz_mat([[int(x) for x in row] for row in matrix.tolist()])


def add_binary_row(pivots, row):
    """Reduce by lowest set bits and add one row if it is independent."""
    while row:
        low = (row & -row).bit_length() - 1
        if low not in pivots:
            pivots[low] = row
            return True
        row ^= pivots[low]
    return False


def local_layout(j, degree):
    """Find a basis of L/4L over R/4R from J in the original integer basis."""
    size = j.nrows()
    pi = identity(size) - j
    pivots = {}
    for row in pi.transpose().tolist():
        add_binary_row(pivots, sum((int(x) % 2) << i for i, x in enumerate(row)))
    lifts = []
    for i in range(size):
        if add_binary_row(pivots, 1 << i):
            lifts.append(i)
    assert len(lifts) * degree == size
    columns = []
    for i in lifts:
        v = column(int(i == k) for k in range(size))
        for _ in range(degree):
            columns.append(values(v))
            v = pi * v
    local = fmpz_mat(columns).transpose()
    determinant = int(local.det())
    assert determinant % 2 == 1
    inverse = local.inv()
    inverse4 = fmpz_mat([[int(x.numerator) * pow(int(x.denominator), -1, 4) % 4
                          for x in row] for row in inverse.tolist()])
    assert all(int(x) % 4 == 0 for x in (inverse4 * local - identity(size)).entries())
    return inverse4, pi, lifts, determinant


def pivot_bits(local_digits, degree):
    for j in range(len(local_digits) // degree):
        part = local_digits[j*degree:(j+1)*degree]
        if part[0] % 2:
            bits = sum((int(v) % 2) << k for k, v in enumerate(part))
            return j, bits, int(part[0]) % 4
    return None


def accepted(layout, u, degree, flags):
    dig = pivot_bits(values(layout * column(u)), degree)
    return (dig is not None and dig[2] == 1 and
            all((dig[1] & mask).bit_count() % 2 == val for mask, val in flags))


def root_orbit(j, word, degree, modulus=None):
    current = column(word)
    orbit = []
    for _ in range(2 * degree):
        row = values(current)
        orbit.append(tuple(z % modulus for z in row) if modulus else row)
        current = j * current
    assert values(current) == tuple(word)
    return orbit


def zero_flags(degree):
    return [(1 << (1 << i), 0) for i in range(degree.bit_length() - 1)]


def avoidance_row(at, rows):
    pivots = {}
    for row in rows:
        add_binary_row(pivots, row)
    if at in pivots:
        return None
    mask = 1 << at
    for i in sorted((i for i in pivots if i < at), reverse=True):
        if (mask & pivots[i]).bit_count() % 2:
            mask ^= 1 << i
    assert all((row & mask).bit_count() % 2 == 0 for row in rows)
    return mask


def exhaust(degree, rank):
    size = degree * rank
    # A unimodular integer shear mixes the two module factors in the rank-two test.
    change = identity(size)
    for i in range(size - 1):
        change[i, i + 1] = i + 2
    if rank > 1:
        change[0, degree] += 3
        extra = identity(size)
        extra[1, 0] = 2
        change = change * extra
    j = integral(change.inv() * action(degree, rank) * change)
    layout, _, lifts, det = local_layout(j, degree)
    flags = [(mask | (mask - 1) // 3, (i + 1) % 2)
             for i, (mask, _) in enumerate(zero_flags(degree))]
    seen = set()
    counts = [0] * rank
    unit_count = 0
    for word in product(range(4), repeat=size):
        if word in seen:
            continue
        info = pivot_bits(values(layout * column(word)), degree)
        orbit = set(root_orbit(j, word, degree, 4))
        seen.update(orbit)
        hits = [v for v in orbit if accepted(layout, v, degree, flags)]
        if info is None:
            assert not hits
        else:
            assert len(orbit) == 2 * degree and len(hits) == 1
            counts[info[0]] += 1
            unit_count += len(orbit)
    assert len(seen) == 4**size
    assert unit_count == 4**size * (2**rank - 1) // 2**rank
    if rank > 1:
        assert abs(det) > 1
    return {"degree": degree, "rank": rank, "units": unit_count, "orbits_by_pivot": counts,
            "local_basis_indices": lifts, "local_basis_determinant": det}


def native_check():
    n, p, omega = 8, 337, 191
    native = reduce_rows(native_basis(n, p, omega), .99)
    basis = fmpz_mat(native).transpose()
    j = integral(basis.inv() * action(n, 1) * basis)
    layout, pi, _, _ = local_layout(j, n)
    minimum = min(map(energy, native))
    while True:
        smaller, nodes = first_in_ball(native, minimum - 1)
        if smaller is None:
            break
        minimum = energy(smaller)
    word, _ = first_in_ball(native, minimum)
    u = integral(basis.inv() * column(word))
    pi_inverse = pi.inv()
    v = 0
    while pivot_bits(values(layout * u), n) is None:
        u = integral(pi_inverse * u)
        v += 1
    assert 0 < v < n // 2
    winners = [w for w in root_orbit(j, values(u), n) if accepted(layout, w, n, zero_flags(n))]
    assert len(winners) == 1
    representative = values(basis * pi**v * column(winners[0]))
    assert energy(representative) == minimum
    assert representative in root_orbit(action(n, 1), word, n)
    return {"input": [n, p, omega], "minimum": minimum, "valuation": v,
            "representative": representative, "lower_shell_nodes": nodes}


def check_gaussian_zero_blocks(size, occupied):
    """Check the existential common rotation against the actual cyclic support."""
    starts = {r for r in range(size)
              if all((r + h) % size not in occupied for h in range(6))}
    numerator = size - 6 * len(occupied)
    assert numerator > 0 and len(starts) >= numerator
    parity = max(range(2), key=lambda a: sum(r % 2 == a for r in starts))
    cycle = [(parity + 6 * j) % size for j in range(size // 2)]
    total = sum(r in starts for r in cycle)
    partial = [0]
    for r in cycle:
        partial.append(partial[-1] + len(cycle) * int(r in starts) - total)
    assert partial[-1] == 0
    origin = cycle[min(range(len(cycle)), key=partial.__getitem__)]
    blocks = size // 6
    zero_indices = [j for j in range(blocks) if (origin + 6 * j) % size in starts]
    for length in range(1, blocks + 1):
        assert sum(j < length for j in zero_indices) * size >= numerator * length
    for order, j in enumerate(zero_indices):
        assert j <= order * size // numerator
        assert all((origin + 6 * j + h) % size not in occupied for h in range(6))
    # The overlap/rotation test above is independent of the native modulus.
    return zero_indices


def gaussian_zero_replay():
    count = 0
    for size, max_weight in ((16, 2), (32, 4), (64, 3)):
        # Rotating one occupied coordinate to zero covers every nonempty support.
        for weight in range(1, max_weight + 1):
            for rest in combinations(range(1, size), weight - 1):
                check_gaussian_zero_blocks(size, {0, *rest})
                count += 1
    size = 256
    extremes = [
        set(range(35)),
        {7 * j for j in range(35)},
        {j * size // 35 for j in range(35)},
        {(4 * j * j + 3 * j) % size for j in range(35)},
        set(),
    ]
    schedules = [check_gaussian_zero_blocks(size, occupied) for occupied in extremes]
    assert all(row[0] == 0 and row[1] <= 5 for row in schedules)
    return {"small_supports": count, "size_256_first_two": [row[:2] for row in schedules],
            "size_256_empty_block_counts": [len(row) for row in schedules]}


def replay():
    # At missing depth 4, adapt the parity row to ban an entire affine panel.
    degree = 8
    generators = [0b011110, 0b101000]
    origin = 0b000001
    mask = avoidance_row(4, generators)
    assert mask is not None and avoidance_row(1, generators) is None
    desired = 1 - ((mask & origin).bit_count() % 2)
    panel = {origin, origin ^ generators[0], origin ^ generators[1],
             origin ^ generators[0] ^ generators[1]}
    assert all((word & mask).bit_count() % 2 != desired for word in panel)
    for start in range(1, 1 << degree, 2):
        u = start
        hits = 0
        for _ in range(degree):
            hits += int((u & 2) == 0 and (u & 4) == 0 and
                        (u & mask).bit_count() % 2 == desired)
            u = (u ^ (u << 1)) % (1 << degree)
        assert hits == 1
    return {"mod4_exhaustions": [exhaust(4, 1), exhaust(2, 2), exhaust(4, 2)],
            "positive_valuation_minimum": native_check(),
            "gaussian_zero_hierarchy": gaussian_zero_replay(),
            "adaptive_binary_cut": {"mask": mask, "value": desired, "banned_panel_size": len(panel)}}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
