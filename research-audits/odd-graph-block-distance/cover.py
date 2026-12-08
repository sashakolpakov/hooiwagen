"""A deterministic 9-subset covering of 32 columns using 16-column masks."""
from itertools import combinations
from pathlib import Path


def rotated(mask):
    return ((mask << 1) & 0xfffefffe) | ((mask >> 15) & 0x00010001)


def orbit(mask):
    for _ in range(16):
        yield mask
        mask = rotated(mask)


def cover():
    # In each tetrad {j, j^8, j^16, j^24}, all six internal edges are
    # partitioned into the three matchings with XOR increments 8,16,24.
    # Every 9-set meets one of the eight tetrads twice. In that matching
    # it occupies at most eight pairs and extends to eight whole pairs.
    masks = set()
    for delta in (8, 16, 24):
        pairs = [(1 << j) | (1 << (j ^ delta)) for j in range(32) if j < (j ^ delta)]
        assert len(pairs) == 16 and sum(pairs) == (1 << 32) - 1
        for chosen in combinations(pairs, 8):
            masks.add(sum(chosen))
    representatives = sorted({min(orbit(x)) for x in masks})
    assert set(y for x in representatives for y in orbit(x)) == masks
    return masks, representatives


if __name__ == '__main__':
    all_masks, reps = cover()
    payload = ''.join(f'{x:08x}\n' for x in reps)
    path = Path(__file__).with_name('masks.hex')
    if path.exists():
        assert path.read_text() == payload
    else:
        path.write_text(payload)
    print(f'{len(all_masks)} distinct masks; {len(reps)} representatives under 16 cyclic shifts.')
