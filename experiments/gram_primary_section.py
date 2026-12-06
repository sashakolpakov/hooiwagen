"""Full-height Gram threshold test by an integral section on primary box bits."""

from itertools import product

from conductor_physical_section import Cell, physical_section
from gram_target_compile import compile_gram, energy
from integral_score_join import Features, binary_basis, hnf


def compile_half(leaves, features):
    if len(leaves) == 1:
        return leaves[0]
    mid = len(leaves) // 2
    left = compile_half(leaves[:mid], features)
    right = compile_half(leaves[mid:], features)
    width = features.size
    candidates = []
    for a, b in product(left.rows, right.rows):
        payload = tuple(b[0] * x + a[0] * z for x, z in zip(a[width:], b[width:]))
        candidates.append(features.plus(a[:width], b[:width]) + payload)
    return Cell(hnf(candidates), left.low + right.low, left.high + right.high)


def primary_words(program, rank_cap, moduli=(3, 5)):
    """Return all actual bounded vectors, or None if the binary rank exceeds cap."""
    features = Features(1, moduli)
    width = len(program.bits)
    leaves = []
    for i, menu in enumerate(program.menus):
        rows = []
        for score, grade, digit in menu:
            assert grade == 0
            payload = [0] * width
            if 1 <= i <= width:
                payload[i - 1] = digit
            rows.append(features.row(score) + tuple(payload))
        scores = [s for s, _, _ in menu]
        leaves.append(Cell(hnf(rows), min(scores), max(scores)))

    if len(leaves) == 1:
        leaves.append(Cell((features.row(0) + (0,) * width,), 0, 0))
    mid = len(leaves) // 2
    left = compile_half(leaves[:mid], features)
    right = compile_half(leaves[mid:], features)
    section = physical_section(left, right, program.budget, features)
    if not section or section[0][0] != 1:
        return set(), 0

    def bits(row):
        return sum((z % 2) << j for j, z in enumerate(row[1:]))
    directions = binary_basis(bits(row) for row in section[1:])
    rank = len(directions)
    if rank > rank_cap:
        return None, rank
    words = set()
    for mask in range(1 << rank):
        code = bits(section[0])
        for j, direction in enumerate(directions):
            if mask >> j & 1:
                code ^= direction
        x = [-r for r in program.bounds]
        for j, (i, place) in enumerate(program.bits):
            x[i] += ((code >> j) & 1) * place
        if all(abs(v) <= r for v, r in zip(x, program.bounds)) and energy(program.gram, x) <= program.budget:
            words.add(tuple(x))
    return words, rank


def main():
    from fractions import Fraction
    large = 1 << 180
    cases = [
        (((large + 1, large), (large, large + 1)), 2, {(-1, 1), (0, 0), (1, -1)}),
        (((1 << 256,),), 1 << 256, {(-1,), (0,), (1,)}),
        (((Fraction(1, 2), Fraction(1, 6)), (Fraction(1, 6), Fraction(7, 3))),
         Fraction(3, 4), {(-1, 0), (0, 0), (1, 0)}),
        (((1,),), 0, {(0,)})
    ]
    for gram, bound, expected in cases:
        program = compile_gram(gram, bound)
        found, rank = primary_words(program, rank_cap=4)
        assert found == expected
        print("compiled leaves", len(program.menus), "primary bits", len(program.bits),
              "affine binary rank", rank, "bounded vectors", sorted(found))
        if rank:
            assert primary_words(program, rank_cap=rank - 1) == (None, rank)


if __name__ == "__main__":
    main()
