"""Compare differential mask prefixes on cyclic absorption templates.

The physical model uses twelve cyclic tiles with a mean-subtracted interval
in one tile. Response energy models equal-variance independent differences.
Signature counts test exact separation of locations in the noiseless limit.
"""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

PERIOD = 631
TILES = 12
BUDGET = 3 * PERIOD
WIDTHS = (1, 4, 8, 16, 32)


def load_archive(path):
    with np.load(path, allow_pickle=False) as data:
        order = int(data["order"])
        assert order == TILES * PERIOD and str(data["bitorder"]) == "little"
        bits = np.unpackbits(
            data["negative_entry_bits"], axis=1, count=order, bitorder="little"
        )
    return 1 - 2 * bits.astype(np.int8)


def paley_core(prime):
    character = -np.ones(prime, dtype=np.int8)
    sites = np.arange(prime)
    character[sites[1:] ** 2 % prime] = 1
    character[0] = -1
    return character[(sites[None, :] - sites[:, None]) % prime]


def centered_responses(block, width):
    """Return signed interval responses scaled by 631 after tile centering."""
    extended = np.concatenate((block, block[:, : width - 1]), axis=1)
    sums = np.pad(np.cumsum(extended, axis=1, dtype=np.int64), ((0, 0), (1, 0)))
    windows = sums[:, width:] - sums[:, :-width]
    return PERIOD * windows - width * block.sum(axis=1)[:, None]


def signature_count(matrix):
    signatures = np.ascontiguousarray(matrix.T, dtype=np.int16)
    assert np.array_equal(signatures, matrix.T)
    row_type = np.dtype((np.void, signatures.dtype.itemsize * signatures.shape[1]))
    return np.unique(signatures.view(row_type).ravel()).size


def localization_control(matrix, core, order12, row_blocks, width):
    def archive_count(blocks):
        row_indices = np.concatenate([i * PERIOD + np.arange(PERIOD) for i in blocks])
        actual = np.concatenate(
            [
                centered_responses(
                    matrix[row_indices, i * PERIOD : (i + 1) * PERIOD], width
                )
                for i in range(TILES)
            ],
            axis=1,
        )
        return signature_count(actual)

    arch_detection_order = archive_count(row_blocks)
    arch_mixed_order = archive_count((0, 4, 8))
    reference = centered_responses(core, width)
    complete = (order12[:3, None, :, None] * reference[None, :, None, :]).reshape(
        BUDGET, -1
    )
    # Use all outer factors per selected shift, then nine more distinct signed rows.
    shift_count, extra = divmod(BUDGET, TILES)
    shifts = np.arange(shift_count + 1) * PERIOD // (shift_count + 1)
    interleaved = (
        reference[shifts, None, None, :] * order12[None, :, :, None]
    ).reshape(-1, TILES * PERIOD)[: shift_count * TILES + extra]
    counts = (
        arch_detection_order,
        arch_mixed_order,
        signature_count(complete),
        signature_count(interleaved),
    )
    assert counts[2] <= 2**3 * PERIOD, counts
    print(
        f"Distinct width-{width} signatures (archive detection, archive mixed, Paley blocks, Paley interleaved): {counts}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    matrix = load_archive(args.archive)
    order = len(matrix)
    order12 = np.ones((TILES, TILES), dtype=np.int64)
    order12[1:, 1:] = paley_core(11)
    assert np.array_equal(order12 @ order12.T, 12 * np.eye(12, dtype=int))
    conventional_core = paley_core(PERIOD)
    assert np.array_equal(
        conventional_core.astype(int) @ conventional_core.astype(int).T,
        (PERIOD + 1) * np.eye(PERIOD, dtype=int) - 1,
    )

    triplets = list(combinations(range(TILES), 3))
    prefixes = np.array(triplets)
    rng = np.random.default_rng(7572)
    random_rows = rng.choice(order, BUDGET, replace=False)
    random_by_block = np.array(
        [np.isin(np.arange(PERIOD) + i * PERIOD, random_rows) for i in range(TILES)]
    )
    objective = []
    localization_blocks = None
    for width in WIDTHS:
        information = np.zeros((TILES, TILES), dtype=np.int64)
        random_information = np.zeros((TILES, PERIOD), dtype=np.int64)
        for row_block in range(TILES):
            row_slice = slice(row_block * PERIOD, (row_block + 1) * PERIOD)
            for tile in range(TILES):
                tile_slice = slice(tile * PERIOD, (tile + 1) * PERIOD)
                scores = centered_responses(matrix[row_slice, tile_slice], width) ** 2
                all_starts = scores.sum(axis=0)
                assert np.all(all_starts == all_starts[0])
                information[row_block, tile] = all_starts[0]
                random_information[tile] += scores[random_by_block[row_block]].sum(
                    axis=0
                )

        denominator = order * PERIOD * width * (PERIOD - width)
        assert np.all(information.sum(axis=0) == denominator)
        prefix_scores = information[prefixes].sum(axis=1) / denominator
        objective.append(prefix_scores.min(axis=1))
        reference = centered_responses(conventional_core, width) ** 2
        assert np.all(reference.sum(axis=0) == reference.sum(axis=0)[0])
        assert np.all(reference.sum(axis=1) == reference.sum(axis=1)[0])
        # Tile signs from the 12-factor disappear after squaring. The 12 additional
        # infinity rows give no contrast after subtracting the tile mean.
        conventional = 3 * int(reference.sum(axis=0)[0]) / denominator
        assert np.isclose(conventional, (PERIOD + 1) / (4 * PERIOD))
        best = int(np.argmax(prefix_scores.min(axis=1)))
        if width == 8:
            localization_blocks = triplets[best]
        print(
            f"width={width:2}: best triplet={triplets[best]}, worst tile={prefix_scores[best].min():.5f}, "
            f"mean={prefix_scores[best].mean():.5f}, random worst={random_information.min() / denominator:.5f}, "
            f"Paley optimum={conventional:.5f}"
        )
    common = int(np.argmax(np.min(objective, axis=0)))
    scores = np.asarray(objective)[:, common]
    print(
        f"One schedule for all widths: {triplets[common]}, worst by width {scores.round(5)}"
    )
    assert localization_blocks is not None
    localization_control(
        matrix, conventional_core, order12, localization_blocks, width=8
    )


if __name__ == "__main__":
    main()
