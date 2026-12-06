"""Count sign-rich auxiliary scopes on an already certified native shell.

The fixture's magnitudes are supplied as diagnostic data. An independent
sign join recovers their native orientation. The lower bound 190 on the
original lattice is the earlier exact affine-chart minimum certificate.
"""

from collections import Counter
from itertools import product

from congruence_dither_anchors import dot, energy
from native_boolean_crt_split import MAGNITUDES, OMEGA, P


def signed_words(coefficients):
    for signs in product((-1, 1), repeat=len(coefficients)):
        yield tuple(s * a for s, a in zip(signs, coefficients, strict=True))


def native_orientation(magnitudes, row):
    support = [i for i, digit in enumerate(magnitudes) if digit]
    split = len(support) // 2
    left, right = support[:split], support[split:]
    row_left = [row[i] for i in left]
    row_right = [row[i] for i in right]
    left_keys = {}
    for x in signed_words([magnitudes[i] for i in left]):
        residue = dot(row_left, x) % P
        assert residue not in left_keys
        left_keys[residue] = x
    answers = []
    for y in signed_words([magnitudes[i] for i in right]):
        x = left_keys.get(-dot(row_right, y) % P)
        if x is None or x[0] < 0:
            continue
        word = [0] * len(magnitudes)
        for i, digit in zip(support, x + y, strict=True):
            word[i] = digit
        answers.append(tuple(word))
    assert len(answers) == 1
    return answers[0]


def add(a, b, moduli):
    return tuple((x + y) % m for x, y, m in zip(a, b, moduli, strict=True))


def scope_count(changes, moduli):
    """Exact multiplicities of additive signatures, with no sign-word list."""
    zero = (0,) * len(moduli)
    counts = Counter({zero: 1})
    for change in changes:
        following = counts.copy()
        for state, count in counts.items():
            following[add(state, change, moduli)] += count
        counts = following
    return counts[zero], len(counts)


def shortest_neutral(changes, available, moduli):
    """Find a nonempty shortest neutral subset in the small auxiliary group."""
    zero = (0,) * len(moduli)
    paths = {}
    for i in available:
        delta = changes[i]
        options = [(delta, (i,))]
        options.extend(
            (add(s, delta, moduli), path + (i,)) for s, path in paths.items()
        )
        for state, path in options:
            if state not in paths or len(path) < len(paths[state]):
                paths[state] = path
    return paths.get(zero, ())


def neutral_blocks(changes, moduli):
    available = sorted(changes)
    blocks = []
    while subset := shortest_neutral(changes, available, moduli):
        blocks.append(subset)
        removed = set(subset)
        available = [i for i in available if i not in removed]
    return blocks


def replay():
    n = len(MAGNITUDES)
    powers = [pow(OMEGA, i, P) for i in range(n)]
    assert pow(OMEGA, n, P) == P - 1
    raw = [(value + P // 2) % P - P // 2 for value in powers]
    original = native_orientation(MAGNITUDES, raw)
    assert (
        original[0] > 0 and energy(original) == 190 and dot(original, powers) % P == 0
    )
    output = []
    for gap_end, reports in (
        (16, ((3, 16), (3, 8))),
        (24, ((3, 24), (3, 12))),
        (31, ((3, 31), (3, 15))),
        (31, ((9, 31),)),
        (31, ((3, 31), (5, 31))),
        (31, ((4, 31),)),
    ):
        active = [i for i in range(1, gap_end) if original[i]]
        moduli = tuple(m for m, _ in reports)
        changes = {
            i: tuple(
                -2 * raw[i] * original[i] % m if i < end else 0 for m, end in reports
            )
            for i in active
        }
        count, states = scope_count(changes.values(), moduli)
        blocks = neutral_blocks(changes, moduli)
        assert len(set(sum(blocks, ()))) == sum(map(len, blocks))
        assert count >= 1 << len(blocks)
        gap_grade = energy(original[1:gap_end])
        assert gap_grade < 190
        for block in blocks:
            assert all(
                sum(changes[i][j] for i in block) % m == 0 for j, m in enumerate(moduli)
            )
            flipped = tuple(-d if i in block else d for i, d in enumerate(original))
            assert energy(flipped) == 190 and dot(flipped, powers) % P

        # Independent cube audit for the shorter gap. The long-gap
        # injectivity follows from the previously certified minimum 190.
        if len(active) <= 10:
            exact = []
            native_labels = set()
            for bits in product((0, 1), repeat=len(active)):
                changed = {i for i, bit in zip(active, bits, strict=True) if bit}
                score = tuple(
                    sum(changes[i][j] for i in changed) % m
                    for j, m in enumerate(moduli)
                )
                if any(score):
                    continue
                exact.append(changed)
                native_labels.add(sum(-2 * raw[i] * original[i] for i in changed) % P)
            assert len(exact) == len(native_labels) == count

        output.append(count)
        print(
            f"gap=[1,{gap_end}) grade={gap_grade} support={len(active)} "
            f"reports={reports} same_signature={count} "
            f"auxiliary_states={states} neutral_blocks={tuple(map(len, blocks))}"
        )
    assert output == [128, 2560, 88064, 116756, 70048, 524288]


if __name__ == "__main__":
    replay()
