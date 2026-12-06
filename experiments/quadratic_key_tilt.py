"""Acquire reciprocal quadratic weights for two diffuse signed-key children."""

from math import isqrt, prod

from flint import fmpq, fmpq_mat

BLOCKS = 25
PATTERN_L = (1, 1, 1, 1)
PATTERN_R = (1, -1, 1, -1)
SPECIAL = (1, 1, -1, -1) * BLOCKS


def identity(size):
    return fmpq_mat([[int(i == j) for j in range(size)] for i in range(size)])


def pattern_columns(pattern, blocks):
    return fmpq_mat(
        [
            [pattern[i % 4] if i // 4 == j else 0 for j in range(blocks)]
            for i in range(4 * blocks)
        ]
    )


def column(values):
    return fmpq_mat([[a] for a in values])


def projector(gram):
    echelon, rank = gram.rref()
    pivots = [
        next(j for j in range(gram.ncols()) if echelon[i, j]) for i in range(rank)
    ]
    basis = fmpq_mat([[gram[i, j] for j in pivots] for i in range(gram.nrows())])
    transposed = basis.transpose()
    return basis * (transposed * basis).inv() * transposed


def transfer_model(pattern, matrix):
    """Compress the quadratic weights onto the independent sign-block choices."""
    cols = pattern_columns(pattern, BLOCKS)
    special = column(SPECIAL)
    scale = 4 * BLOCKS
    regular_quad = (cols.transpose() * matrix * cols) / scale
    special_weight = (special.transpose() * matrix * special)[0, 0] / scale
    return pattern, regular_quad, special_weight


def partition(model, prefix):
    pattern, quad, special_weight = model
    allowed = [{-1, 1} for _ in range(BLOCKS)]
    for i, sign in enumerate(prefix):
        allowed[i // 4].intersection_update([sign * pattern[i % 4]])
    count = prod(map(len, allowed))
    score = fmpq(0)
    if count:
        means = [sum(group) // len(group) for group in allowed]
        score += count * sum(quad[i, i] for i in range(BLOCKS))
        pinned = [i for i, mean in enumerate(means) if mean]
        score += (
            2
            * count
            * sum(
                quad[i, j] * means[i] * means[j]
                for k, i in enumerate(pinned)
                for j in pinned[:k]
            )
        )
    score += special_weight * sum(
        all(s == phase * t for s, t in zip(prefix, SPECIAL)) for phase in (-1, 1)
    )
    return score


def list_pairs(left, right):
    live = [((), ())]
    peak = priced = 0
    for step in range(8 * BLOCKS):
        updated = []
        for lprefix, rprefix in live:
            for bit in (-1, 1):
                lnext = (*lprefix, bit) if step < 4 * BLOCKS else lprefix
                rnext = rprefix if step < 4 * BLOCKS else (*rprefix, bit)
                priced += 1
                if partition(left, lnext) * partition(right, rnext) >= 1:
                    updated.append((lnext, rnext))
        live = updated
        peak = max(peak, len(live))
    return {a for a, b in live if a == b}, priced, peak


def main():
    assert isqrt(BLOCKS) ** 2 == BLOCKS
    word_count = 1 << BLOCKS
    dimensions = 4 * BLOCKS
    ident = identity(dimensions)
    cols_l = pattern_columns(PATTERN_L, BLOCKS)
    cols_r = pattern_columns(PATTERN_R, BLOCKS)
    special = column(SPECIAL)
    extra = 2 * special * special.transpose()
    gl = (word_count * cols_l * cols_l.transpose() + extra) / dimensions
    gr = (word_count * cols_r * cols_r.transpose() + extra) / dimensions
    left_support, right_support = projector(gl), projector(gr)
    shared = left_support * right_support
    assert shared.transpose() == shared and shared * shared == shared
    assert shared.rank() == 1
    left_exclusive, right_exclusive = left_support - shared, right_support - shared
    assert not (left_exclusive * right_exclusive).rank()
    assert left_exclusive.rank() == right_exclusive.rank() == BLOCKS
    residual = ident - left_exclusive - right_exclusive
    for component in (left_exclusive, right_exclusive, residual):
        assert component.transpose() == component and component * component == component
    weight_l = left_exclusive / word_count + word_count * right_exclusive + residual
    weight_r = word_count * left_exclusive + right_exclusive / word_count + residual
    assert weight_l * weight_r == ident
    assert gl * gr == 4 * shared

    left = transfer_model(PATTERN_L, weight_l)
    right = transfer_model(PATTERN_R, weight_r)
    assert partition(left, ()) == partition(right, ()) == 3
    pairs, priced, peak = list_pairs(left, right)
    assert pairs == {SPECIAL, tuple(-a for a in SPECIAL)}
    assert peak <= 9
    print(
        f"{word_count} exclusive keys per side, 2 shared, feature dimension {dimensions}"
    )
    print(
        f"second-moment fidelity 2, rational product 9, {priced} prefixes, peak {peak}"
    )


if __name__ == "__main__":
    main()
