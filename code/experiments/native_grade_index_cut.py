"""Acquire finite-index cuts on all residue fibers of one Boolean grade.

The dynamic program propagates the *integer span* of the augmented feature
vectors. Physical masks are enumerated separately, only for the final audit.
Requires python-flint for integer row Hermite normal form.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import comb, prod

from flint import fmpz_mat


def row_hnf(rows):
    if not rows:
        return ()
    reduced = fmpz_mat(rows).hnf()
    return tuple(tuple(int(entry) for entry in row)
                 for row in reduced.tolist() if any(row))


def feature_edit(basis, position, n):
    # Bit n-1 is reconstructed from the grade, so it is omitted.
    if position == n - 1:
        return basis
    column = position + 1
    return tuple(row[:column] + (row[column] + row[0],) + row[column + 1:]
                 for row in basis)


def acquire(n, p, weights, grade):
    start = (1,) + (0,) * (n - 1)
    layer = {(0, 0): (start,)}
    stats = Counter()
    for position, weight in enumerate(weights):
        remaining = n - position - 1
        next_bases = {}
        for (ones, residue), basis in layer.items():
            for bit in (0, 1):
                new_ones = ones + bit
                if new_ones > grade or new_ones + remaining < grade:
                    continue
                new_r = (residue + bit * weight) % p
                key = new_ones, new_r
                contribution = feature_edit(basis, position, n) if bit else basis
                stats["transitions"] += 1
                if key in next_bases:
                    rows = next_bases[key] + contribution
                    stats["HNF merges"] += 1
                    stats["largest HNF rows"] = max(stats["largest HNF rows"], len(rows))
                    next_bases[key] = row_hnf(rows)
                else:
                    next_bases[key] = contribution
        layer = next_bases
        stats["visited nonempty states"] += len(layer)
        stats["peak layer states"] = max(stats["peak layer states"], len(layer))
    result = {r: row_hnf(basis) for (ones, r), basis in layer.items()}
    assert all(ones == grade for ones, _ in layer)
    return result, stats


def binary_nullspace(rows, dimension):
    # Reduced row-echelon form over F2, pivoting in physical feature order.
    vectors = [sum((entry % 2) << j for j, entry in enumerate(row)) for row in rows]
    rank = 0
    pivots = []
    for col in range(dimension):
        pivot = next((i for i in range(rank, len(vectors)) if vectors[i] >> col & 1), None)
        if pivot is None:
            continue
        vectors[rank], vectors[pivot] = vectors[pivot], vectors[rank]
        for i in range(len(vectors)):
            if i != rank and vectors[i] >> col & 1:
                vectors[i] ^= vectors[rank]
        pivots.append(col)
        rank += 1
    result = []
    for free in sorted(set(range(dimension)) - set(pivots)):
        solution = 1 << free
        for row, pivot in zip(vectors[:rank], pivots):
            solution |= ((row >> free) & 1) << pivot
        result.append(solution)
    return tuple(result)


@dataclass(frozen=True)
class Cut:
    residue: int
    index: int
    parity_forms: tuple


def select(result, n, p, weights, grade):
    ranks = Counter()
    indices = Counter()
    cuts = []
    for r in range(p):
        basis = result.get(r, ())
        ranks[len(basis)] += 1
        # Substituting b[n-1] = grade*h - sum(b[0:n-1]) gives this
        # congruence for every element of the propagated lattice.
        native = (grade * weights[-1] - r, *(w - weights[-1] for w in weights[:-1]))
        assert any(a % p for a in native)
        assert all(sum(a * b for a, b in zip(native, row)) % p == 0 for row in basis)
        if len(basis) != n:
            continue
        index = prod(basis[j][j] for j in range(n))
        assert index > 0 and index % p == 0
        indices[index] += 1
        if index > p:
            forms = binary_nullspace(basis, n)
            assert bool(forms) == (index % 2 == 0)
            cuts.append(Cut(r, index, forms))
    return ranks, indices, cuts


def direct_audit(n, p, weights, grade, result, cuts):
    masks = defaultdict(list)
    for sites in combinations(range(n), grade):
        word = sum(1 << j for j in sites)
        r = sum(weights[j] for j in sites) % p
        masks[r].append(word)
    assert sum(map(len, masks.values())) == comb(n, grade)
    feature_mask = (1 << (n - 1)) - 1
    for r in range(p):
        rows = [(1,) + tuple((word >> j) & 1 for j in range(n - 1)) for word in masks[r]]
        assert row_hnf(rows) == result.get(r, ()), r
    for cut in cuts:
        for form in cut.parity_forms:
            support, rhs = form >> 1, form & 1
            assert support and not (support >> (n - 1))
            assert all(((word & support).bit_count() & 1) == rhs for word in masks[cut.residue])
            # A unit shift by p in a selected feature coordinate preserves
            # grade after adjusting the last digit; the same prime congruence
            # permits this point and this acquired parity form excludes it.
            word = masks[cut.residue][0]
            witness = [1] + [(word >> j) & 1 for j in range(n - 1)]
            coordinate = (support & -support).bit_length()
            witness[coordinate] += p
            last = grade - sum(witness[1:])
            assert (sum(x * w for x, w in zip(witness[1:], weights)) + last * weights[-1]) % p == cut.residue
            assert sum(v for j, v in enumerate(witness) if form >> j & 1) % 2 == 1
            assert (word & feature_mask).bit_count() in (grade - 1, grade)
    return masks


def main():
    n, p, root, grade = 16, 449, 221, 7
    assert pow(root, n, p) == p - 1
    weights = [pow(root, j, p) for j in range(n)]
    result, stats = acquire(n, p, weights, grade)
    ranks, indices, cuts = select(result, n, p, weights, grade)
    print("Input (n, p, root, grade):", (n, p, root, grade))
    print("DP charges:", dict(stats), "final HNF normalizations:", len(result))
    print("Rational rank -> residue count:", dict(sorted(ranks.items())))
    print("Full-rank absolute index -> residue count:", dict(sorted(indices.items())))
    print("Full-rank strict cuts:", len(cuts))
    masks = direct_audit(n, p, weights, grade, result, cuts)
    print("Independent masks checked:", sum(map(len, masks.values())),
          "complete integer modules recomputed:", p)
    for cut in cuts:
        displayed = [(f"0x{form >> 1:04x}", form & 1) for form in cut.parity_forms]
        print("r =", cut.residue, "index =", cut.index, "ordinary assignments =", len(masks[cut.residue]),
              "parity (support, rhs) =", displayed)


if __name__ == "__main__":
    main()
