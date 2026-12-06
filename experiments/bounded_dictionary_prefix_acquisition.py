"""Acquire an exact native prefix by a bounded dictionary with unknown scale."""

from collections import Counter

from electrical_response_cube_limits import physical_chart
from flint import fmpq, fmpq_mat
from signed_prefix_cube_limits import fit_linear_nuisance, psd, sum_matrices


def centered(x, prime):
    return (x + prime // 2) % prime - prime // 2


def circular_interval(center, radius, prime):
    if 2 * radius + 1 >= prime:
        return [(0, prime - 1)]
    lower, upper = (center - radius) % prime, (center + radius) % prime
    return [(lower, upper)] if lower <= upper else [(0, upper), (lower, prime - 1)]


def tight_center(weights, scale, prime, radius):
    intervals = {(0, prime - 1)}
    for raw in weights:
        residue = centered(scale * raw, prime)
        if abs(residue) <= radius:
            continue
        choices = circular_interval(residue, radius, prime)
        choices += circular_interval(-residue, radius, prime)
        intervals = {
            (max(a, c), min(b, d))
            for a, b in intervals
            for c, d in choices
            if max(a, c) <= min(b, d)
        }
        if not intervals:
            return None
    return min(a for a, _ in intervals)


def scale_pool(weights, pivot, prime, error_bound):
    candidates = None
    for raw in weights:
        differences = {(raw - a * pivot) % prime for a in (-1, 0, 1)}
        if 0 in differences:
            continue
        options = set()
        for difference in differences:
            inverse = pow(difference, -1, prime)
            options.update(
                e * inverse % prime
                for e in range(-error_bound, error_bound + 1)
                if e % prime
            )
        candidates = options if candidates is None else candidates & options
    return {1} if candidates is None else candidates


def acquire(weights, prime, radius):
    tested = set()
    for pivot in weights:
        pool = scale_pool(weights, pivot, prime, 2 * radius)
        for scale in sorted(pool - tested):
            tested.add(scale)
            center = tight_center(weights, scale, prime, radius)
            if center is None:
                continue
            entries = []
            for raw in weights:
                options = [
                    (a, centered(scale * raw - a * center, prime)) for a in (-1, 0, 1)
                ]
                c, e = min(options, key=lambda option: (abs(option[1]), option[0]))
                assert abs(e) <= radius
                entries.append((c, e))
            return scale, center, entries, len(tested)
    raise AssertionError("No dictionary at the written bound")


def suffix_tables(entries):
    tables = [Counter() for _ in range(len(entries) + 1)]
    tables[-1][0, 0] = 1
    for i in range(len(entries) - 1, -1, -1):
        c, e = entries[i]
        for (u, v), count in tables[i + 1].items():
            for sign in (-1, 1):
                tables[i][u + sign * c, v + sign * e] += count
    return tables


def unrank(entries, tables, key, index):
    x, y = key
    signs = []
    for i, (c, e) in enumerate(entries):
        for sign in (-1, 1):
            next_key = (x - sign * c, y - sign * e)
            ways = tables[i + 1][next_key]
            if index < ways:
                signs.append(sign)
                x, y = next_key
                break
            index -= ways
        else:
            raise AssertionError("Invalid exact rank address")
    assert (x, y, index) == (0, 0, 0)
    return tuple(signs)


def verify_positive_prefix(winner, prime):
    signs, raw, original_p = physical_chart()
    assert prime == original_p
    discrepancy = [value - prime for value in raw]
    fit = fit_linear_nuisance(signs, discrepancy)
    blocks = []
    for x, f, delta in zip(signs, fit, discrepancy):
        if x[:3] == winner[:3]:
            column = fmpq_mat([[a] for a in f])
            blocks.append(
                (column * column.transpose()) * fmpq(1 - delta * delta, len(winner))
            )
    assert not psd(-sum_matrices(blocks, len(winner)))


def main():
    n, prime, omega = 8, 113, 35
    sites = (1, 3, 5, 6, 7)
    weights = [centered(pow(omega, i, prime), prime) for i in sites]
    assert tight_center(weights, 1, prime, 6) is None
    scale, center, entries, tests = acquire(weights, prime, 6)
    assert (scale, center) == (43, 30)
    tables = suffix_tables(entries)
    good = [
        (key, count)
        for key, count in tables[0].items()
        if (center * key[0] + key[1]) % prime == 0
    ]
    assert sum(count for _, count in good) == 2
    words = [
        unrank(entries, tables, key, j) for key, count in good for j in range(count)
    ]
    fixed_carry = [x for x in words if sum(a * s for a, s in zip(weights, x)) == prime]
    assert len(fixed_carry) == 1 and len(fixed_carry[0]) == len(sites) < n
    verify_positive_prefix(fixed_carry[0], prime)
    print(
        f"input-acquired scale {scale}, generator {center}, tight scale tests {tests}"
    )
    print(f"actual suffix counter widths: {tuple(map(len, tables))}")
    print(
        f"two original native words, unique carry-{prime} signs {fixed_carry[0]}, positive literal depth 3"
    )


if __name__ == "__main__":
    main()
