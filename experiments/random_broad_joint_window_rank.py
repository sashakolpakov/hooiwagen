"""Certify ranks of random bands on both physical halves of a native shell."""

import math
import random
from bisect import bisect_left, bisect_right
from collections import defaultdict

from congruence_dither_anchors import ball


def half_tables(weights, prime, cap):
    labels = defaultdict(set)
    sizes = defaultdict(int)
    for grade, word in ball(len(weights), cap):
        labels[grade].add(sum(x * a for x, a in zip(word, weights)) % prime)
        sizes[grade] += 1
    return labels, sizes


def probe_length(source_size, probes, prime):
    low, high = 2, prime
    assert high**probes >= 16 * source_size
    while low < high:
        mid = (low + high) // 2
        if mid**probes >= 16 * source_size:
            high = mid
        else:
            low = mid + 1
    return low


def widest_dyadic_bin(prime, length):
    start = prime // length + 1
    bins = []
    while start <= prime // 2:
        end = min(2 * start - 1, prime // 2)
        bins.append((start, end - start + 1))
        start = end + 1
    return max(bins, key=lambda band: band[1])


def staircase(left, right, prime, scales, windows, shifts):
    widths = [length // 2 for _, length in windows]
    top = windows[-1][0] + windows[-1][1] - 1
    aa = []
    bb = []
    for a in left:
        x = [(t * a + shift) % prime for t, shift in zip(scales, shifts)]
        if all(value < width for value, width in zip(x, widths)):
            aa.append((x[-1], a))
    for b in right:
        y = [(t * b - shift) % prime for t, shift in zip(scales, shifts)]
        if (
            all(
                (value - start) % prime < width
                for value, (start, _), width in zip(y[:-1], windows[:-1], widths[:-1])
            )
            and (top - y[-1]) % prime < widths[-1]
        ):
            bb.append(((top - y[-1]) % prime, b))
    aa.sort()
    bb.sort()
    ai = bi = 0
    pairs = []
    while ai < len(aa) and bi < len(bb):
        ax, a = aa[ai]
        bi = bisect_left(bb, (ax, -1), lo=bi)
        if bi == len(bb):
            break
        bx, b = bb[bi]
        pairs.append((a, b))
        ai = bisect_right(aa, (bx, prime), lo=ai + 1)
        bi += 1
    for i, (a, _) in enumerate(pairs):
        for j, (_, b) in enumerate(pairs):
            hit = all(
                (t * (a + b) - start) % prime < length
                for t, (start, length) in zip(scales, windows)
            )
            assert hit == (i <= j)
    return len(pairs)


def binary_rank(left, right, prime, scales, windows):
    allowed = bytearray(
        all(
            (t * s - start) % prime < length
            for t, (start, length) in zip(scales, windows)
        )
        for s in range(prime)
    )
    pivots = {}
    for a in left:
        row = bytearray((len(right) + 7) // 8)
        for j, b in enumerate(right):
            if allowed[(a + b) % prime]:
                row[j // 8] |= 1 << (j % 8)
        code = int.from_bytes(row, "little")
        while code:
            pivot = code.bit_length() - 1
            previous = pivots.get(pivot)
            if previous is None:
                pivots[pivot] = code
                break
            code ^= previous
    return len(pivots), sum(allowed)


def run():
    n, prime, root = 16, 47809, 21588
    assert pow(root, n, prime) == prime - 1
    weights = [pow(root, j, prime) for j in range(n)]
    left, ls = half_tables(weights[: n // 2], prime, 8)
    right, rs = half_tables(weights[n // 2 :], prime, 8)
    for grade in range(1, 9):
        found = any(
            (-a) % prime in right[grade - j] for j in range(grade + 1) for a in left[j]
        )
        assert found == (grade == 8)
    a, b = sorted(left[4]), sorted(right[4])
    source_size = sum(ls[j] * rs[8 - j] for j in range(9))
    match_rank = sum((-x) % prime in right[4] for x in a)
    print(
        f"Native dimension {n}, true grade 8, source size {source_size}, split residues {len(a)}, {len(b)}, exact native rank {match_rank}"
    )
    rng = random.Random(59)
    for h in (2, 3):
        length = probe_length(source_size, h, prime)
        outer = (widest_dyadic_bin(prime, length),) * h
        radius = prime // length
        central = ((-radius, 2 * radius + 1),) * h
        stats = []
        for k in range(8):
            scales = tuple(rng.randrange(prime) for _ in range(h))
            minors = []
            for _ in range(8):
                shifts = tuple(rng.randrange(prime) for _ in range(h))
                minors.append(staircase(a, b, prime, scales, outer, shifts))
            ranks = binary_rank(a, b, prime, scales, outer)
            assert max(minors) <= ranks[0] and ranks[0] > 0
            stats.append((max(minors), ranks[0], ranks[1]))
            if not k:
                one = binary_rank(a, b, prime, scales[:1], central[:1])
                final = binary_rank(a, b, prime, scales, central)
                assert final == (match_rank, 1)
                print(
                    f"h={h}, M={length}, central radius {radius}, first/complete central ranks and label counts {one}, {final}"
                )
        ranges = tuple((min(col), max(col)) for col in zip(*stats))
        print(
            f"h={h}, outer bin {outer[0]}, 8 independent banks (minor/GF2 rank/labels) ranges {ranges}"
        )
    assert math.comb(8, 4) * 16 + 16 == ls[4] == rs[4]


if __name__ == "__main__":
    run()
