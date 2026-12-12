"""Verify carry separator identities and physical ranks at an empty native grade."""

from collections import Counter
from itertools import groupby, pairwise

from balanced_split_shell_count import integer_ball
from flint import fmpz_mat
from foreign_pair_field_line import CAP, POWERS, ROOT, N, P


def bounded_window(a, b, k):
    """Test the common-prefix elimination using its three doubled inequalities."""
    scale = 1 << k
    d = abs(a - b)
    r = (a + b) % (4 * scale) - 2 * scale
    return -d <= r < d and -2 * scale <= r - d and r + d < 2 * scale


def changes(left, right):
    ordered = sorted([(x, 0) for x in left] + [(x, 1) for x in right])
    return [
        (a, b) if color_a == 0 else (b, a)
        for (a, color_a), (b, color_b) in pairwise(ordered)
        if color_a != color_b
    ]


def hinge_certificate(left, right):
    common = set(left) & set(right)
    ordered = sorted(
        [(x, 0) for x in set(left) - common] + [(x, 1) for x in set(right) - common]
    )
    runs = [next(group) for _, group in groupby(ordered, key=lambda entry: entry[1])]
    if runs[0][1] == 1:
        runs = runs[1:]
    groups = [tuple(x for x, _ in runs[i : i + 4]) for i in range(0, len(runs) - 3, 4)]
    for i, (a_low, _, a_high, _) in enumerate(groups):
        for j, (_, b_low, _, b_high) in enumerate(groups):
            double_contrast = (
                max(0, a_low - b_low)
                - max(0, a_low - b_high)
                - max(0, a_high - b_low)
                + max(0, a_high - b_high)
            )
            assert double_contrast == (b_low - a_high if i == j else 0)
    return len(groups)


def signed_sibling_certificate(by_prefix, k):
    siblings = [
        (by_prefix[first], by_prefix[first + 1])
        for first in by_prefix
        if first % 2 == 0 and first + 1 in by_prefix
    ]

    def signed_weight(a, b):
        high_bit = (a ^ b).bit_length() - 1
        return (-1) ** high_bit * (high_bit + 1)

    expected_diagonal = 2 * (signed_weight(0, 1 << k) - signed_weight(0, 2 << k))
    for i, ((a, _), (a2, _)) in enumerate(siblings):
        for j, ((_, b), (_, b2)) in enumerate(siblings):
            double_contrast = (
                signed_weight(a, b)
                - signed_weight(a, b2)
                - signed_weight(a2, b)
                + signed_weight(a2, b2)
            )
            assert double_contrast == (expected_diagonal if i == j else 0)
    return len(siblings)


def block_certificate(left, right):
    depth = P.bit_length()
    nodes = set()
    common = set(left) & set(right)
    for a, b in changes(set(left) - common, set(right) - common):
        k = (a ^ b).bit_length() - 1
        node = (k, a >> (k + 1))
        assert node not in nodes
        nodes.add(node)
    block_counts = []
    deepest_pairs = []
    best_scale = None
    peak_siblings = 0
    for k in range(depth):
        blocks = {}
        entries = []
        for a in left:
            row = []
            for b in right:
                crossing = bounded_window(a, b, k)
                assert crossing == ((a ^ b).bit_length() - 1 == k)
                row.append(int(crossing))
                if crossing:
                    orientation = (a >> k) & 1
                    prefix = a >> (k + 1)
                    blocks.setdefault((prefix, orientation), (a, b))
            entries.append(row)
        block_counts.append(len(blocks))
        assert fmpz_mat(entries).rank() == len(blocks)
        pairs_by_prefix = {key[0]: pair for key, pair in blocks.items()}
        peak_siblings = max(
            peak_siblings, signed_sibling_certificate(pairs_by_prefix, k)
        )
        if len(pairs_by_prefix) > len(deepest_pairs):
            best_scale = k
            deepest_pairs = list(pairs_by_prefix.values())
    assert sum(block_counts) >= len(nodes)
    equality = [[int(a == b) for b in right] for a in left]
    assert fmpz_mat(equality).rank() == len(common)
    for a in left:
        for b in right:
            assert sum(bounded_window(a, b, k) for k in range(depth)) == (a != b)

    rows, cols = zip(*deepest_pairs)
    assert best_scale is not None
    weighted = [[depth - (a ^ b).bit_length() + 1 for b in cols] for a in rows]
    for i, a in enumerate(rows):
        for j, b in enumerate(cols):
            gram_sum = sum(a >> k == b >> k for k in range(best_scale + 1, depth + 1))
            assert weighted[i][j] == gram_sum
    assert fmpz_mat(weighted).rank() == len(deepest_pairs)
    return len(nodes), block_counts, len(deepest_pairs), peak_siblings


def values_and_quotients(power_row, multiplier, grade):
    weights = [(multiplier * a + P // 2) % P - P // 2 for a in power_row]
    out = {}
    for q, word in integer_ball(len(weights), grade):
        if q == grade:
            raw = sum(a * x for a, x in zip(weights, word))
            quotient, reading = divmod(raw, P)
            out.setdefault(reading, quotient)
    return out


def main():
    mu = min(
        q
        for q, word in integer_ball(N, CAP)
        if q and sum(a * x for a, x in zip(POWERS, word)) % P == 0
    )
    assert mu == CAP == 7
    grade = (mu - 1) // 2
    m = N // 2
    left_base = values_and_quotients(POWERS[:m], 1, grade)
    right_base = values_and_quotients(tuple(-a for a in POWERS[m:]), 1, grade)
    assert not (left_base.keys() & right_base.keys())
    count, g = max(
        (
            len(
                changes([g * a % P for a in left_base], [g * b % P for b in right_base])
            ),
            g,
        )
        for g in range(1, P)
    )
    left = values_and_quotients(POWERS[:m], g, grade)
    right = values_and_quotients(tuple(-a for a in POWERS[m:]), g, grade)
    assert len(changes(left, right)) == count
    assert set(left) == {g * a % P for a in left_base}
    assert set(right) == {g * b % P for b in right_base}
    alt, ranks, weighted, siblings = block_certificate(left, right)

    adjacency_quotients = Counter((left[a], right[b]) for a, b in changes(left, right))
    (qa, qb), retained = adjacency_quotients.most_common(1)[0]
    arm_left = [a for a in left if left[a] == qa]
    arm_right = [b for b in right if right[b] == qb]
    arm_alt, arm_ranks, arm_weighted, _ = block_certificate(arm_left, arm_right)
    assert arm_alt >= retained

    print(f"n={N} p={P} omega={ROOT} mu={mu}, exact half-energies {grade}+{grade}")
    print(
        f"g={g}, changes={alt}, individual ranks={ranks}, weighted minor rank={weighted}"
    )
    print(
        f"signed sibling rank={siblings}, hinge contrast rank={hinge_certificate(left, right)}"
    )
    print(
        f"carry pair {(qa, qb)}, changes={arm_alt}, ranks={arm_ranks}, weighted minor rank={arm_weighted}"
    )
    first_right = values_and_quotients(tuple(-a for a in POWERS[m:]), g, mu - grade)
    first_alt, first_ranks, first_weighted, _ = block_certificate(left, first_right)
    first_common = len(set(left) & set(first_right))
    assert first_common > 0
    print(
        f"first grade {grade}+{mu - grade}, common labels={first_common}, "
        f"foreign changes after removing common labels={first_alt}, "
        f"ranks={first_ranks}, weighted minor rank={first_weighted}"
    )


if __name__ == "__main__":
    main()
