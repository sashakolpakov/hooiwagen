"""Count independent native label blocks in balanced half-pair matrices."""

from collections import defaultdict

from balanced_split_shell_count import integer_ball
from flint import fmpz_mat
from foreign_pair_field_line import CAP, POWERS, N, residue


def energy(word):
    return sum(x * x for x in word)


def first_shell():
    shell = {
        word for grade, word in integer_ball(N, CAP) if grade and not residue(word)
    }
    assert len(shell) == 16 and {energy(x) for x in shell} == {CAP}
    return shell


def incidence_rank(edges):
    left = sorted({u for u, _ in edges})
    right = sorted({v for _, v in edges})
    return fmpz_mat([[int((u, v) in edges) for v in right] for u in left]).rank()


def statistics(matches, key):
    cells = defaultdict(lambda: defaultdict(set))
    count = 0
    labels = set()
    for label, u, v in matches:
        cell = key(u, v)
        if cell is None:
            continue
        cells[cell][label].add((u, v))
        labels.add(label)
        count += 1
    blocks = [block for cell in cells.values() for block in cell.values()]
    ranks = sum(map(incidence_rank, blocks))
    assert len(labels) <= len(blocks) <= ranks <= count
    return len(cells), len(labels), len(blocks), ranks, count


def raw_parity(word):
    return sum(x * h for x, h in zip(word, POWERS)) % 2


def crossed_parity(u, v):
    left, right = raw_parity(u), raw_parity(v)
    if left != right:
        return None
    return u[0], v[0], left, right


def main():
    shell = first_shell()
    fibers = defaultdict(list)
    for _, word in integer_ball(N, (CAP + 1) // 2):
        fibers[residue(word)].append(word)
    matches = []
    found = set()
    assert max(map(len, fibers.values())) == 4
    for label, bucket in fibers.items():
        for u in bucket:
            for v in bucket:
                difference = tuple(x - y for x, y in zip(u, v))
                if energy(difference) == CAP:
                    assert difference in shell
                    matches.append((label, u, v))
                    found.add(difference)
    assert found == shell and len(matches) == 1120
    separated = statistics(matches, lambda u, v: ())
    crossed = statistics(matches, lambda u, v: (u[0], v[0]))
    gated = statistics(matches, crossed_parity)
    assert separated == (1, 336, 336, 736, 1120)
    assert crossed == (5, 336, 822, 900, 1120)
    assert gated == (8, 224, 492, 492, 560)
    print(
        f"Cells, labels, nonempty blocks, rank sum, matches: {separated}, {crossed}, {gated}"
    )


if __name__ == "__main__":
    main()
