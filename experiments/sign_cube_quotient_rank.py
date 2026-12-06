"""Exact modular-rank cuts after low-degree signed failure on a native cube."""

from collections import Counter, defaultdict
from itertools import combinations, product

from congruence_dither_anchors import SplitBall
from flint import fmpq, fmpq_mat
from overflow_regression_cuts import first_overflow, terminal_targets
from targeted_polynomial_prefix import positive_direction


def basis(n, degree):
    return [
        sum(1 << i for i in members)
        for k in range(degree + 1)
        for members in combinations(range(n), k)
    ]


def multiply(a, b):
    terms = defaultdict(fmpq)
    for i, x in a.items():
        for j, y in b.items():
            terms[i | j] += x * y
    return {i: x for i, x in terms.items() if x}


def add_scaled(left, right, scale=1):
    for i, value in right.items():
        left[i] = left.get(i, fmpq(0)) + scale * value
        if not left[i]:
            del left[i]


def vector(poly, marks):
    return [poly.get(i, 0) for i in marks]


def kernel(matrix):
    reduced, rank = matrix.rref()
    n = matrix.ncols()
    pivots = [next(j for j in range(n) if reduced[i, j]) for i in range(rank)]
    output = []
    for j in sorted(set(range(n)).difference(pivots)):
        column = [0] * n
        column[j] = 1
        for i, pivot in enumerate(pivots):
            column[pivot] = -reduced[i, j]
        output.append(column)
    return output


def raw_gram(products, weight, n):
    return fmpq_mat(
        [
            [
                sum(
                    value * (1 << (n - mark.bit_count()))
                    for mark, value in multiply(multiply(a, b), weight).items()
                )
                for b in products
            ]
            for a in products
        ]
    )


def raw_identity_cut(coefficients, target):
    n = len(coefficients)
    read = {0: -target}
    read.update({1 << i: value for i, value in enumerate(coefficients)})
    phi = [{0: 1}] + [{1 << i: 1} for i in range(n)]
    square = multiply(read, read)
    signed = {i: -x for i, x in square.items()}
    add_scaled(signed, {0: 1})
    foreign = multiply(square, {i: -x for i, x in signed.items()})
    nuisance = [multiply(read, p) for p in phi]
    full = raw_gram(phi + nuisance, signed, n)
    columns = len(phi)
    K = fmpq_mat(
        [
            [full[columns + i, columns + j] for j in range(columns)]
            for i in range(columns)
        ]
    )
    cross = fmpq_mat(
        [[full[i, columns + j] for j in range(columns)] for i in range(columns)]
    )
    correction = cross * K.inv()
    fitted = [p.copy() for p in phi]
    for i, row in enumerate(fitted):
        for j, term in enumerate(nuisance):
            add_scaled(row, term, -correction[i, j])

    for name, source, degree in (("unfitted", phi, 2), ("fitted", fitted, 1)):
        stack = source.copy()
        following = source.copy()
        for _ in range(degree):
            following = [multiply(p, read) for p in following]
            stack += following
        gram = raw_gram(stack, signed, n)
        assert positive_direction(gram) is None
        support = raw_gram(stack, foreign, n)
        projection = [row[:columns] for row in kernel(support)]
        raw = vector(read, basis(n, 1))
        rank = fmpq_mat(projection).rank() if projection else 0
        assert fmpq_mat(projection + [raw]).rank() == 1
        print(
            f"{name} stack degree {degree}: signed nonpositive, "
            f"projected zero-block row rank {rank} within the raw row"
        )


def residue_gram(coefficients, target, modulus, degree, work):
    n = len(coefficients)
    terms = basis(n, 2 * degree)
    zero = [0] * modulus
    zero[0] = 1
    table = {mark: zero.copy() for mark in terms}
    for i, coefficient in enumerate(coefficients):
        new = {mark: [0] * modulus for mark in terms}
        bit = 1 << i
        for mark, counts in table.items():
            for residue, count in enumerate(counts):
                if not count:
                    continue
                if not mark & bit:
                    new[mark][residue] += count
                    work["residue_mark_updates"] += 1
                new[mark][(residue + coefficient) % modulus] += count
                work["residue_mark_updates"] += 1
        table = new
    roots = basis(n, degree)
    gram = fmpq_mat([[table[i | j][target % modulus] for j in roots] for i in roots])
    return roots, gram


def native():
    n, p, omega, e = 8, 113, 35, 5
    sites = (1, 3, 5, 6, 7)
    weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    raw_coeff = [weights[i] for i in sites]
    target = p
    scale, _, edges, _, width = first_overflow(weights, p, e, e)
    assert scale == 1 and width == 6
    state = (0, 0)
    for i, edge_row in enumerate(edges):
        transition = {(a, digit): (b, score) for a, b, digit, score in edge_row}
        if i in sites:
            plus, minus = transition[state, 1], transition[state, -1]
            assert plus == (minus[0], -minus[1])
            state = plus[0]
        else:
            state, error = transition[state, 0]
            assert error == 0
    assert (state, target) in set(terminal_targets(edges, p, scale))
    # Convert the physical signs to bits, preserving the literal integer line.
    coeff = [2 * a for a in raw_coeff]
    target += sum(raw_coeff)
    raw_identity_cut(coeff, target)

    marks = basis(e, 1)
    raw = vector({0: -target, **{1 << i: a for i, a in enumerate(coeff)}}, marks)
    rows = [raw]
    work = Counter()
    for modulus in (2, 3, 4, 5):
        _, gram = residue_gram(coeff, target, modulus, 1, work)
        rows += kernel(gram)
        print(
            f"mod {modulus}: population={gram[0, 0]}, "
            f"affine support rank={gram.rank()}, joint constraints={fmpq_mat(rows).rank()}"
        )
    eq = fmpq_mat(rows)
    assert eq.rank() == 5
    reduced, rank = eq.rref()
    pivot = [next(j for j in range(e + 1) if reduced[i, j]) for i in range(rank)]
    free = sorted(set(range(e + 1)).difference(pivot))
    assert 0 not in free
    output = []
    for seed in product((0, 1), repeat=len(free)):
        trial = [0] * (e + 1)
        for jp, value in zip(free, seed):
            trial[jp] = value
        for ri, jp in enumerate(pivot):
            trial[jp] = -sum(reduced[ri, j] * trial[j] for j in free)
        if trial[0] != 1 or not all(t in (0, 1) for t in trial[1:]):
            continue
        word = [0] * n
        for site, bit in zip(sites, trial[1:]):
            word[site] = 2 * int(bit) - 1
        if sum(a * b for a, b in zip(word, weights)) == p:
            output.append(tuple(word))
    assert len(output) == 1
    # Only now perform an independent original-grade audit.
    truth = {f for f in SplitBall(p, weights, e).fiber(0, e) if any(f)}
    assert len(truth) == 32 and set(output) <= truth
    assert all(sum(v * v for v in f) == e for f in truth)
    print(f"native p={p} recovered {output}, one remaining free bit, work={dict(work)}")


def synthetic():
    coefficients = [61, 46, 46, 46, 51, 51]
    target = 61
    n = len(coefficients)
    work = Counter()
    rows = []
    for modulus in (3, 5):
        _, linear = residue_gram(coefficients, target, modulus, 1, work)
        assert linear.rank() == n + 1
        marks, gram = residue_gram(coefficients, target, modulus, 2, work)
        rows.extend(kernel(gram))
    whole = fmpq_mat(rows)
    rank = whole.rank()
    cuts = []
    for i, j in combinations(range(n), 2):
        proposed = {1 << i: 1, 1 << j: -1}
        squared = vector(multiply(proposed, proposed), marks)
        if fmpq_mat(rows + [squared]).rank() == rank:
            cuts.append((i, j))
    assert (4, 5) in cuts
    print(
        f"synthetic: each affine hull full, combined exact PSD square cuts={cuts}, "
        f"work={dict(work)}"
    )


if __name__ == "__main__":
    native()
    synthetic()
