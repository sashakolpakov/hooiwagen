"""Verify a binary cycle-code Construction A family using exact integer arithmetic.

Run: python3 experiments/non_lcd_cycle_code.py

Layer i has two vertices. Each joins both vertices in layers i+1 and i+2.
The lift consists of integer edge labels whose odd support is an even subgraph.
The eight edge types give eight negacyclic coefficient tracks.
"""

from itertools import combinations, product
from math import gcd


def gf2_rank(rows):
    pivots = {}
    for value in rows:
        while value:
            index = value.bit_length() - 1
            if index not in pivots:
                pivots[index] = value
                break
            value ^= pivots[index]
    return len(pivots)


def cycle_basis(columns):
    """Every dependent incidence column contributes one independent kernel word."""
    pivots = {}
    cycles = []
    for edge, syndrome in enumerate(columns):
        support = 1 << edge
        while syndrome:
            index = syndrome.bit_length() - 1
            if index not in pivots:
                pivots[index] = syndrome, support
                break
            other_syndrome, other_support = pivots[index]
            syndrome ^= other_syndrome
            support ^= other_support
        else:
            cycles.append(support)
    return cycles


def xor_rows(rows):
    result = 0
    for row in rows:
        result ^= row
    return result


def boundary(support, columns):
    result = 0
    while support:
        bit = support & -support
        result ^= columns[bit.bit_length() - 1]
        support ^= bit
    return result


def graph(layers):
    edges = []
    for gap, source, target in product((1, 2), (0, 1), (0, 1)):
        for i in range(layers):
            left = 2 * i + source
            right = 2 * ((i + gap) % layers) + target
            edges.append(tuple(sorted((left, right))))
    assert len(set(edges)) == len(edges) == 8 * layers
    return edges


def triangle_supports(edges):
    adjacency = [set() for _ in range(1 + max(v for edge in edges for v in edge))]
    edge_at = {edge: i for i, edge in enumerate(edges)}
    for u, v in edges:
        adjacency[u].add(v)
        adjacency[v].add(u)
    result = set()
    for u, v in edges:
        for w in adjacency[u] & adjacency[v]:
            if v < w:
                support = sorted((edge_at[u, v], edge_at[u, w], edge_at[v, w]))
                result.add(tuple(support))
    return result


def edge_components(edge_count, triples):
    """Count components of the relation 'occurs in a common triangle'."""
    adjacent = [set() for _ in range(edge_count)]
    for a, b, c in triples:
        adjacent[a].update((b, c))
        adjacent[b].update((a, c))
        adjacent[c].update((a, b))
    remaining = set(range(edge_count))
    components = 0
    while remaining:
        todo = [remaining.pop()]
        components += 1
        while todo:
            fresh = remaining.intersection(adjacent[todo.pop()])
            todo.extend(fresh)
            remaining.difference_update(fresh)
    return components


def hermitian_profile(word, n):
    """Sum x_i*bar(x_i) over the eight Z[X]/(X^n+1) tracks."""
    result = [0] * n
    coords = [(*divmod(edge, n), sign) for edge, sign in word]
    for track, i, a in coords:
        for other, j, b in coords:
            if track == other:
                wrap, index = divmod(i - j, n)
                result[index] += (-1 if wrap % 2 else 1) * a * b
    return tuple(result)


def ring_product(a, b):
    size = len(a)
    result = [0] * size
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            wrap, index = divmod(i + j, size)
            result[index] += (-1 if wrap else 1) * x * y
    return result


def field_norm(a):
    """Repeatedly norm A(X²)+X B(X²) to A(Y)²-Y B(Y)²."""
    while len(a) > 1:
        even = ring_product(a[::2], a[::2])
        odd = ring_product(a[1::2], a[1::2])
        a = [even[0] + odd[-1]] + [even[i] - odd[i - 1] for i in range(1, len(even))]
    return a[0]


def verify(n):
    edges = graph(n)
    edge_at = {edge: i for i, edge in enumerate(edges)}
    columns = [(1 << u) | (1 << v) for u, v in edges]
    rows = [0] * (2 * n)
    for i, (u, v) in enumerate(edges):
        rows[u] |= 1 << i
        rows[v] |= 1 << i
        moved = tuple(sorted(((u + 2) % (2 * n), (v + 2) % (2 * n))))
        assert edge_at[moved] == (i // n) * n + (i + 1) % n
    assert all(row.bit_count() == 8 for row in rows)
    cycles = cycle_basis(columns)
    cut_rank = gf2_rank(rows)
    assert cut_rank == 2 * n - 1 and len(cycles) == gf2_rank(cycles) == 6 * n + 1

    laplacian = [
        sum((((left & right).bit_count() % 2) << j) for j, right in enumerate(rows))
        for left in rows
    ]
    lap_rank = gf2_rank(laplacian)
    hull = cut_rank + len(cycles) - gf2_rank(rows + cycles)
    layer_cuts = [rows[2 * i] ^ rows[2 * i + 1] for i in range(n)]
    parity_cuts = [xor_rows(rows[2 * i] for i in range(a, n, 2)) for a in (0, 1)]
    assert all(boundary(cut, columns) == 0 for cut in layer_cuts + parity_cuts)
    assert gf2_rank(layer_cuts) == n - 1
    assert gf2_rank(layer_cuts + parity_cuts) == hull == n + 1
    assert lap_rank == n - 2 and hull == 2 * n - lap_rank - 1

    # Exhaust all supports of weight at most three via the incidence syndromes.
    # Weight three is complete by looking up the sum of the first two columns.
    column_at = {column: i for i, column in enumerate(columns)}
    assert 0 not in column_at and len(column_at) == len(columns)
    triples = set()
    for i, j in combinations(range(len(columns)), 2):
        k = column_at.get(columns[i] ^ columns[j], -1)
        if k > j:
            triples.add((i, j, k))
    expected = set()
    for i in range(n):
        for a, b, c in product(range(2), repeat=3):
            vertices = [2 * i + a, 2 * ((i + 1) % n) + b, 2 * ((i + 2) % n) + c]
            indices = [edge_at[tuple(sorted(pair))] for pair in combinations(vertices, 2)]
            expected.add(tuple(sorted(indices)))
    assert triples == triangle_supports(edges) == expected and len(triples) == 8 * n

    # Through energy three, all nonzero integral entries must be ±1.
    # Each lifted sign choice has the same binary boundary as its support.
    shell = {tuple(zip(t, signs)) for t in triples for signs in product((-1, 1), repeat=3)}
    profiles = set()
    for word in shell:
        assert boundary(sum(1 << edge for edge, _ in word), columns) == 0
        assert sum(sign * sign for _, sign in word) == 3
        gap_two = [(edge, sign) for edge, sign in word if edge >= 4 * n]
        assert len(gap_two) == 1
        # At 2e on a supporting edge, ordinary reflection has coefficient ±4/3.
        assert (4 * gap_two[0][1]) % 3
        profiles.add(hermitian_profile(word, n))
    assert len(shell) == 64 * n
    expected_profiles = {(3,) + (0,) * (n - 1)}
    expected_profiles.update((3, t) + (0,) * (n - 3) + (-t,) for t in (-1, 1))
    assert profiles == expected_profiles
    # On the gap-two track the full cyclotomic line reflection of 2e has
    # coefficient 2-4/h. Each norm below is odd and >1, so h cannot divide 4.
    norms = sorted({abs(field_norm(h)) for h in profiles})
    assert all(value > 1 and gcd(value, 2) == 1 for value in norms)

    # Triangle vectors of energy 3 and axes 2e of energy 4 each lie in an
    # individual orthogonal summand, since a split word would cost at least 6.
    # Nonzero pairings between them put all axes in one summand.
    components = edge_components(len(edges), triples)
    assert components == 1
    print(f"n={n:2d}  vertices={2*n}  edges={len(edges)}  incidence rank={cut_rank}  "
          f"cycle dimension={len(cycles)}  Laplacian rank={lap_rank}  hull={hull}")
    print(f"      triangles={len(triples)}  squared minimum=3  signed minima={len(shell)}  "
          f"ordinary/marked reflecting minima=0/0  edge-triangle components={components}")
    print(f"      distinct absolute field norms of shortest Hermitian profiles={norms}")


if __name__ == "__main__":
    for layers in (8, 16, 32):
        verify(layers)
