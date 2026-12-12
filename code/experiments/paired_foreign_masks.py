"""Learn two cancellation-preserving mask groups from physical support transfers.

The degree-16 native input has two explicitly constructed score charts. Their
support records, including sign and score, are available to the learner. It
receives neither raw-key pairings, hidden mask subspaces nor a winning score.
Small sparse physical chart enumeration prices the columns in this replay.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from random import Random

from reciprocal_feature_selection import binary_field, kernel, parity, pivots

DIGITS = (-2, -1, 1, 2)


@dataclass(frozen=True)
class Record:
    key: int
    bits: int
    weight: int
    scores: tuple


def records(n):
    # Price by actual physical positive and negative slots. The learner does
    # not sort, partition or match the resulting records by their native keys.
    out = []
    for k in range(n):
        for l in range(k + 1, n):
            for pos, neg in ((1, -2), (2, -1)):
                i = k + int(pos == 2)
                j = l + int(neg == -2)
                if not (1 <= i <= j < n) or j == i + 1:
                    continue
                bit1 = 4 * k + DIGITS.index(pos)
                bit2 = 4 * l + DIGITS.index(neg)
                out.append(
                    Record(
                        pos * 2**k + neg * 2**l,
                        (1 << bit1) | (1 << bit2),
                        1 if pos == 2 else -1,
                        (i + j, 2 * i + j),
                    )
                )
    return out


def binary_column(z):
    return sum(int(a) << i for i, a in enumerate(z.polynomial().coeffs()))


def coefficient_rows(columns):
    rows = [0] * max((c.bit_length() for c in columns), default=0)
    for j, s in enumerate(columns):
        while s:
            bit = s & -s
            rows[bit.bit_length() - 1] |= 1 << j
            s ^= bit
    return rows


def learn(table, p, n, field, point, templates):
    width = 4 * n
    values = [field(0) for _ in range(width)]
    augmentation = 0
    for word in table:
        augmentation ^= word.bits
        value = point**word.key
        bits = word.bits
        while bits:
            bit = bits & -bits
            values[bit.bit_length() - 1] += value
            bits ^= bit
    cols = [binary_column(v) for v in values]
    native_cols = [binary_column(point ** (p * j)) for j in templates]
    assert len(pivots(native_cols)) == len(native_cols)
    full = tuple(kernel(coefficient_rows(cols + native_cols), width + len(native_cols)))
    masks = tuple(pivots(row & ((1 << width) - 1) for row in full).values())
    # A one at the lowest affine column will mean an inconsistent 0=1.
    equations = [(a << 1) | parity(a & augmentation) for a in masks]
    return masks, equations


def audit_group(table, p, masks, width):
    # Inspect literal physical bins outside the selector to test both the
    # pair promise and the finite fingerprint at its actual sample point.
    hist = defaultdict(list)
    for item in table:
        hist[item.key].append(item)
    differences = []
    for r, items in hist.items():
        if r % p:
            assert len(items) == 2 and sum(x.weight for x in items) == 0
            differences.append(items[0].bits ^ items[1].bits)
    assert len(masks) + len(pivots(differences)) == width
    assert not any(parity(d & a) for d in differences for a in masks)


def solve_bits(rows, width):
    normal = pivots(rows)
    if 0 in normal or len(normal) != width:
        return None
    # The augmented vector starts with its constant coordinate fixed to one.
    x = 1
    for k, row in sorted(normal.items()):
        if parity(x & row):
            x |= 1 << k
    return x >> 1


def main():
    n, p, omega = 16, 65537, 2
    assert pow(omega, n, p) == p - 1
    all_words = records(n)
    assert len({v.bits for v in all_words}) == len(all_words)
    # Safe on the whole signed energy-five ball with literal raw coefficients.
    radius = 5 * 2 ** (n - 1)
    templates = tuple(range(-(radius // p), radius // p + 1))
    field = binary_field()
    rng = Random(20261204)
    point = field([rng.getrandbits(1) for _ in range(521)])
    assert not point.is_zero()
    charts = []
    for family in range(2):
        tables = defaultdict(list)
        for item in all_words:
            tables[item.scores[family]].append(item)
        out = {}
        for score, table in sorted(tables.items()):
            masks, eqs = learn(table, p, n, field, point, templates)
            audit_group(table, p, masks, 4 * n)
            out[score] = (masks, eqs)
        charts.append(out)

    # Scan the full Cartesian product of attained scores. Look for a physical
    # word in both selected charts using the reconstructed bits and original
    # checks; no desired carry, sign pattern or matching score pair is given.
    found = {}
    work = Counter()
    for s, (left, el) in charts[0].items():
        for t, (right, er) in charts[1].items():
            work["score pairs"] += 1
            bits = solve_bits((*el, *er), 4 * n)
            if bits is None:
                continue
            x = []
            for i in range(n):
                slot = (bits >> (4 * i)) & 15
                if slot and slot & (slot - 1):
                    break
                x.append(DIGITS[slot.bit_length() - 1] if slot else 0)
            if len(x) != n or sum(a * a for a in x) != 5:
                continue
            raw = sum(a * 2**i for i, a in enumerate(x))
            if raw % p:
                continue
            nz = [(i, a) for i, a in enumerate(x) if a]
            if len(nz) != 2:
                continue
            (k, a), (l, b) = nz
            if (a, b) not in ((2, -1), (1, -2)):
                continue
            i, j = k + int(a == 2), l + int(b == -2)
            if not (1 <= i <= j < n) or j == i + 1 or (i + j, 2 * i + j) != (s, t):
                continue
            found[(s, t)] = (tuple(x), 4 * n - len(left), 4 * n - len(right))
    # The full signed lower grades have either one ±2 or ≤4 distinct signed
    # powers of two. Their integer sum is nonzero, of magnitude less than p.
    assert 2 ** (n - 1) + 2 ** (n - 2) + 2 ** (n - 3) + 2 ** (n - 4) < p and 2**n < p
    assert len(found) == n - 1
    witness, codim1, codim2 = found[16, 24]
    assert (codim1, codim2) == (7, 3) and witness[7:9] == (2, -1)
    print(
        "Native input, physical records, native carry templates",
        (n, p, omega),
        len(all_words),
        templates,
    )
    print(
        "Actual support fingerprints, score pairs, verified native minima",
        sum(map(len, charts)),
        work["score pairs"],
        len(found),
    )
    print(
        "Central scores, individual codimensions, combined rank, witness",
        (16, 24),
        (codim1, codim2),
        4 * n,
        witness,
    )


if __name__ == "__main__":
    main()
