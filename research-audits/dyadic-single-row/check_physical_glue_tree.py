"""Independent exact checks for residual Hermite factors and excluded-point ties."""

from collections import defaultdict
from itertools import product
from math import prod

from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form as hnf


def components(matrix):
    remaining = set(range(matrix.rows))
    groups = []
    while remaining:
        stack = [min(remaining)]
        group = set()
        while stack:
            i = stack.pop()
            if i in group:
                continue
            group.add(i)
            stack.extend(j for j in remaining - group
                         if matrix[i, j] or matrix[j, i])
        remaining -= group
        groups.append(tuple(sorted(group)))
    return groups


def check_residual():
    pairs = [(0, 4), (1, 3), (2, 5)]
    moduli = [(2**61-1)**2, (2**89-1)*(2**31-1), 2**127-1]
    n = 6
    base, shared = eye(n), eye(n)
    for (i, j), modulus in zip(pairs, moduli):
        base[i, i], base[i, j] = modulus, -1
    shared[4, 4], shared[4, 3], shared[4, 5] = 12, -1, -1
    basis = base*shared
    for i in range(n):
        basis[:, i] += (i+7)*basis[:, (i+1) % n]
    index = abs(int(basis.det()))
    residual = index
    for p in (2, 3, 5, 7, 11, 13):
        while residual % p == 0:
            residual //= p
    assert index == 12*prod(moduli)
    big = hnf(basis.row_join(residual*eye(n)))
    groups = components(big)
    assert groups == pairs
    indices = []
    for mask in range(1 << n):
        axes = [eye(n)[:, i] for i in range(n) if mask >> i & 1]
        joined = basis.row_join(Matrix.hstack(*axes)) if axes else basis
        indices.append(int(hnf(joined).det()))
    small_cuts = 0
    for mask in range(64):
        overlap, rem = divmod(index, indices[mask]*indices[63 ^ mask])
        assert rem == 0
        split = any(((mask >> i) ^ (mask >> j)) & 1 for i, j in groups)
        assert (overlap > 16) == split
        if not split:
            small_cuts += 1
            assert overlap == (1 if mask in (0, 63) else 12)
    print(f"{index.bit_length()}-bit index; components {groups};"
          f" {small_cuts}/64 cuts have overlap at most 16")

    choices = [[(a, b) for a, b in product(range(-2, 3), repeat=2)
                if (a+b) % modulus == 0 and a*a+b*b <= 4]
               for modulus in moduli]
    joined = set()
    for assignment in product(*choices):
        if sum(b for _, b in assignment) % 12:
            continue
        word = [0]*n
        for (i, j), (a, b) in zip(groups, assignment):
            word[i], word[j] = a, b
        if 0 < sum(x*x for x in word) <= 4:
            joined.add(tuple(word))
    inverse = basis.inv()
    brute = {w for w in product(range(-2, 3), repeat=n)
             if 0 < sum(x*x for x in w) <= 4
             and all(x.q == 1 for x in inverse*Matrix(w))}
    assert joined == brute and len(brute) == 6
    assert {sum(x*x for x in w) for w in brute} == {4}
    print("Six physical minima of squared length 4 verified in the input basis.")


def check_ties():
    domain = list(product(range(-12, 13), repeat=2))
    cases = 0
    for center in [(0, 0), (1, -1), (1, 1)]:
        def energy(point):
            x, y = [2*z-c for z, c in zip(point, center)]
            return 2*x*x+2*x*y+3*y*y  # at least x*x+y*y
        groups = defaultdict(list)
        for word in domain:
            groups[tuple(x % 2 for x in word)].append(word)
        for forbidden in [(0, 0), (0, 1), (-1, 1), (1, 0)]:
            cheapest = min(energy(w) for w in domain if w != forbidden)
            assert cheapest < 100  # every such point is inside the search box
            expected = {w for w in domain if w != forbidden and energy(w) == cheapest}
            candidates = set()
            for words in groups.values():
                u = min(words, key=lambda w: (energy(w), w))
                candidates.update([u, tuple(2*a-b for a, b in zip(forbidden, u))])
            candidates.discard(forbidden)
            best = min(map(energy, candidates))
            assert {w for w in candidates if energy(w) == best} == expected
            cases += 1
    print(f"All optimal ties matched in {cases} parity-and-reflection checks.")


if __name__ == "__main__":
    check_residual()
    check_ties()
