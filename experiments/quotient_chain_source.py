"""Decode long binary blocks by a one-variable congruence in the original rows."""
from itertools import product
from math import gcd

from sympy import Matrix, ZZ, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp
from sympy.ntheory.modular import solve_congruence


def basis(columns, dim):
    return hermite_normal_form(Matrix.hstack(*columns)) if columns else zeros(dim, 0)


def bounded_class(column, rhs, lattice, length, cap):
    """All z below 2**length with column*z = rhs modulo lattice, up to cap+1."""
    if lattice.cols:
        diag, left, _ = smith_normal_decomp(lattice, domain=ZZ)
        col, target = left * column, left * rhs
    else:
        diag, col, target = lattice, column, rhs
    exact = None
    residues = []
    for i, (a, b) in enumerate(zip(col, target)):
        a, b = int(a), int(b)
        mod = abs(int(diag[i, i])) if i < diag.cols else 0
        if mod:
            g = gcd(a, mod)
            if b % g:
                return []
            mod //= g
            if mod > 1:
                residues.append(((b // g) * pow(a // g, -1, mod) % mod, mod))
        elif a:
            if b % a or exact is not None and b // a != exact:
                return []
            exact = b // a
        elif b:
            return []
    ceiling = 1 << length
    if exact is not None:
        return [exact] if 0 <= exact < ceiling and all(exact % m == r for r, m in residues) else []
    solution = solve_congruence(*residues) if residues else (0, 1)
    if solution is None:
        return []
    start, step = map(int, solution)
    return list(range(start, min(ceiling, start + step * (cap + 1)), step))


def block_value(columns, z):
    return sum((v for j, v in enumerate(columns) if z >> j & 1), zeros(columns[0].rows, 1))


def check():
    # The first row of a block gives a binary integer, but every later
    # set bit also affects the following row by one.
    dim, length = 7, 43
    axes = [Matrix.eye(dim)[:, i] for i in range(dim)]
    blocks = []
    for i in range(dim):
        blocks.append([(1 << j) * axes[i] + (axes[i+1] if j and i+1 < dim else zeros(dim, 1))
                       for j in range(length)])
    defects = [basis([col - 2 * prev for prev, col in zip(B, B[1:])], dim) for B in blocks]
    truth = [(pow(13, 39+i, (1 << length) - 5) + i) % (1 << length) for i in range(dim)]
    rhs = sum((block_value(B, z) for B, z in zip(blocks, truth)), zeros(dim, 1))
    remaining = list(reversed(range(dim)))
    decoded, skipped = {}, 0
    while remaining:
        for i in remaining:
            cols = [v for k in remaining if k != i for v in blocks[k]]
            exterior = basis(cols, dim)
            defect_cols = defects[i].columnspace()
            if not decoded:
                assert basis(cols + defect_cols, dim) == exterior
            allowed = bounded_class(blocks[i][0], rhs, basis(exterior.columnspace()+defect_cols, dim), length, 1)
            assert allowed
            if len(allowed) > 1:
                skipped += 1
                continue
            z, = allowed
            decoded[i] = z
            rhs -= block_value(blocks[i], z)
            remaining.remove(i)
            break
        else:
            raise AssertionError("all blocks overflowed")
    assert not any(rhs) and [decoded[i] for i in range(dim)] == truth
    print(f"{dim * length} bits, {dim} forced blocks, {skipped} unaffordable scans, no branches")

    # Exercise finite-order, free and mixed quotients independently.
    checked = 0
    for matrix, column in [(Matrix.diag(6,10), Matrix([2,3])),
                           (Matrix([[2],[4]]), Matrix([1,3])),
                           (zeros(2,0), Matrix([1,-2]))]:
        for target in product(range(-2,7), repeat=2):
            t = Matrix(target)
            vals = [z for z in range(32) if basis(matrix.columnspace()+[t-column*z],2) == basis(matrix.columnspace(),2)]
            for cap in (1,32):
                assert bounded_class(column,t,matrix,5,cap) == vals[:cap+1]
            checked += 1
    print(f"{checked} exact target comparisons, tested capped and uncapped")


if __name__ == "__main__":
    check()
