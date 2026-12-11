"""Verify both degree-64 discriminant extensions, using python-flint."""

from flint import fmpz_mat, nmod_mat

from check_rank_two_pointed_genus import DEGREE, SEAM_PRIME, SEAM_ROOT


def identity(size):
    return fmpz_mat([[int(i == j) for j in range(size)] for i in range(size)])


def integral(matrix):
    assert all(value.denominator == 1 for value in matrix.entries())
    return fmpz_mat(matrix.nrows(), matrix.ncols(), [int(v) for v in matrix.entries()])


def direct_sum(first, second):
    zeros = [0] * DEGREE
    return fmpz_mat([row + zeros for row in first.tolist()] +
                    [zeros + row for row in second.tolist()])


def ideal_data(prime, root):
    n = DEGREE
    powers = [pow(root, i, prime) for i in range(n)]
    error = (pow(root, n, prime**2) + 1) // prime
    inverse_derivative = pow(n * pow(root, n - 1, prime), -1, prime)
    lifted_root = root - prime * (error * inverse_derivative % prime)
    assert pow(lifted_root, n, prime**2) == prime**2 - 1

    # Build the numerator lattice p*I from p*P and a lift at the reciprocal site.
    rows = [[0] * n for _ in range(n)]
    rows[0][0] = prime**2
    for i in range(1, n):
        rows[i][0] = -prime * powers[i]
        rows[i][i] = prime
    pole = powers.copy()
    pole[0] -= sum(c * pow(lifted_root, i, prime**2)
                   for i, c in enumerate(pole)) % prime**2
    hnf = fmpz_mat(rows + [pole]).hnf()
    numerator_basis = fmpz_mat(hnf.tolist()[:n])
    assert abs(numerator_basis.det()) == prime**n

    gram_numerator = numerator_basis * numerator_basis.transpose()
    assert all(v % prime**2 == 0 for v in gram_numerator.entries())
    gram = fmpz_mat(n, n, [v // prime**2 for v in gram_numerator.entries()])
    shift = fmpz_mat([[int(k == i + 1) - int(i == n - 1 and k == 0)
                       for k in range(n)] for i in range(n)])
    mark = integral(numerator_basis * shift * numerator_basis.inv())
    seam_powers = [pow(SEAM_ROOT, i, SEAM_PRIME) for i in range(n)]
    row = [sum(a * b for a, b in zip(vec, seam_powers)) *
           pow(prime, -1, SEAM_PRIME) % SEAM_PRIME for vec in numerator_basis.tolist()]
    return gram, mark, row


def check_gram(source, tag):
    p = SEAM_PRIME
    size = 2 * DEGREE
    product_gram = direct_sum(source[0], tag[0])
    product_mark = direct_sum(source[1], tag[1])
    row = source[2] + [-x % p for x in tag[2]]
    pivot = next(i for i, value in enumerate(row) if value)
    kernel = identity(size)
    for i in range(size):
        if i != pivot:
            kernel[i, pivot] = -row[i] * pow(row[pivot], -1, p) % p
    kernel[pivot, pivot] = p
    change = identity(size)
    for i in range(1, size):
        change[i, i - 1] = i % 5 - 2
    basis = change * kernel
    gram = basis * product_gram * basis.transpose()
    mark = integral(basis * product_mark * basis.inv())
    assert gram.det() == p**2
    assert nmod_mat(gram.tolist(), p).rank() == size - 2

    for root in (SEAM_ROOT, pow(SEAM_ROOT, -1, p)):
        equations = gram.tolist() + (mark.transpose() - root * identity(size)).tolist()
        vectors, dimension = nmod_mat(equations, p).nullspace()
        assert dimension == 1
        vector = fmpz_mat([[int(vectors[i, 0]) for i in range(size)]])
        assert (vector * gram * vector.transpose())[0, 0] % p**2 == 0
        in_original_product = all(value % p == 0 for value in (vector * basis).entries())
        assert in_original_product == (root == SEAM_ROOT)
        print(f"eigenvalue {root}, lift belongs to original product: {in_original_product}")


if __name__ == "__main__":
    low = ideal_data(1153, 1096)
    high = ideal_data(10369, 4379)
    for source in (low, high):
        check_gram(source, low)
