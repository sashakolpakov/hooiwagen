"""Check canonical balanced splits and tensor cuts in a small native example."""

from collections import defaultdict
from itertools import chain
from math import isqrt

from balanced_split_shell_count import integer_ball
from flint import fmpz_mat
from foreign_pair_field_line import CAP, POWERS, N, P, residue


def energy(word):
    return sum(x * x for x in word)


def canonical_split(word, grade):
    cap = (grade + 1) // 2
    left = [0] * len(word)
    used = 0
    for i, digit in enumerate(word):
        if used >= grade - cap:
            break
        new_energy = used + digit * digit
        if new_energy <= cap:
            left[i] = digit
            used = new_energy
            continue
        room_left = cap - used
        room_right = cap - (grade - new_energy)
        amount = abs(digit) - isqrt(room_right)
        assert 0 < amount < abs(digit) and amount <= isqrt(room_left)
        left[i] = amount if digit > 0 else -amount
        break
    right = tuple(a - b for a, b in zip(left, word))
    assert max(energy(left), energy(right)) <= cap
    return (*left, *right)


def sparse_matrix_rank(entries):
    """Find exact rank by factoring the bipartite support into components."""
    left_neighbors = defaultdict(set)
    right_neighbors = defaultdict(set)
    for left, right in entries:
        left_neighbors[left].add(right)
        right_neighbors[right].add(left)
    unvisited = set(left_neighbors)
    rank = 0
    while unvisited:
        first = unvisited.pop()
        rows = [first]
        columns = set()
        for left in rows:
            new_columns = left_neighbors[left] - columns
            columns.update(new_columns)
            for right in new_columns:
                new_rows = unvisited & right_neighbors[right]
                unvisited.difference_update(new_rows)
                rows.extend(new_rows)
        rank += fmpz_mat(
            [[int(right in left_neighbors[left]) for right in columns] for left in rows]
        ).rank()
    return rank


def rank_sequence(pairs, order):
    return [
        sparse_matrix_rank(
            (
                tuple(pair[i] for i in order[:cut]),
                tuple(pair[i] for i in order[cut:]),
            )
            for pair in pairs
        )
        for cut in range(len(order) + 1)
    ]


def compressed_ranks(pairs):
    output = []
    for cut in range(N + 1):
        keys = defaultdict(set)
        for pair in pairs:
            u, v = pair[:N], pair[N:]
            left_diff = tuple(a - b for a, b in zip(u[:cut], v[:cut]))
            label = sum(a * w for a, w in zip(left_diff, POWERS)) % P
            keys[energy(left_diff), label].add(
                ((energy(u[:cut]), energy(v[:cut])), (energy(u[cut:]), energy(v[cut:])))
            )
        output.append(sum(map(sparse_matrix_rank, keys.values())))
    return output


def check_crossing_rectangles(grade, scalar_order):
    """Check that all canonical grade records partition into full rectangles."""
    position = {digit: at for at, digit in enumerate(scalar_order)}
    first = [min(position[i], position[N + i]) for i in range(N)]
    second = [max(position[i], position[N + i]) for i in range(N)]
    closure = sorted(range(N), key=second.__getitem__)
    groups = defaultdict(set)
    records = set()
    for word in grade:
        pair_in_closure_order = canonical_split(tuple(word[i] for i in closure), CAP)
        pair = [0] * (2 * N)
        prefix = 0
        cut = None
        for at, i in enumerate(closure):
            pair[i] = pair_in_closure_order[at]
            pair[N + i] = pair_in_closure_order[N + at]
            if cut is None:
                next_energy = prefix + word[i] ** 2
                if 2 * next_energy > CAP:
                    cut = second[i]
                else:
                    prefix = next_energy
        assert cut is not None
        pair = tuple(pair)
        assert pair not in records
        records.add(pair)
        crossed = tuple(
            (pair[i], pair[N + i]) for i in range(N) if first[i] < cut <= second[i]
        )
        groups[cut, prefix, crossed].add(
            (
                tuple(pair[i] for i in scalar_order[:cut]),
                tuple(pair[i] for i in scalar_order[cut:]),
            )
        )
    assert sum(map(len, groups.values())) == len(grade)
    for entries in groups.values():
        left = {row for row, _ in entries}
        right = {column for _, column in entries}
        assert len(left) * len(right) == len(entries)
    return len(groups)


def main():
    words = list(integer_ball(N, CAP))
    shell = {word for q, word in words if q and not residue(word)}
    assert len(shell) == 16 and {energy(word) for word in shell} == {CAP}
    grade = [word for q, word in words if q == CAP]
    canonical = {canonical_split(word, CAP) for word in grade}
    assert len(canonical) == len(grade) == 5504
    native_canonical = {canonical_split(word, CAP) for word in shell}

    fibers = defaultdict(list)
    for _, word in integer_ball(N, (CAP + 1) // 2):
        fibers[residue(word)].append(word)
    pairs = {
        (*u, *v)
        for fiber in fibers.values()
        for u in fiber
        for v in fiber
        if energy(tuple(a - b for a, b in zip(u, v))) == CAP
    }
    assert len(pairs) == 1120 and native_canonical <= pairs
    assert {tuple(pair[i] - pair[N + i] for i in range(N)) for pair in pairs} == shell

    interleaved = list(chain.from_iterable((i, N + i) for i in range(N)))
    separated = list(range(2 * N))
    lagged = [
        0,
        1,
        N,
        *chain.from_iterable((i, N + i - 1) for i in range(2, N)),
        2 * N - 1,
    ]
    reversed_right = list(chain.from_iterable((i, 2 * N - 1 - i) for i in range(N)))
    ranks = {}
    for name, order in (
        ("interleaved", interleaved),
        ("half first", separated),
        ("one-site lag", lagged),
        ("opposite positions", reversed_right),
    ):
        assert sorted(order) == separated
        ranks[name] = rank_sequence(pairs, order)
        print(f"{name}: {ranks[name]}")
        print(
            f"  verified first-crossing rectangles: {check_crossing_rectangles(grade, order)}"
        )
    assert ranks["interleaved"][::2] == compressed_ranks(pairs)
    assert ranks["half first"][N] == 736
    canonical_ranks = rank_sequence(native_canonical, interleaved)
    print(f"Canonical source ranks: {canonical_ranks}")
    print(
        f"All {len(grade)} physical grade-{CAP} words have distinct legal canonical splits"
    )


if __name__ == "__main__":
    main()
