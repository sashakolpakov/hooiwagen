"""Certify all-depth signed squared-prefix failure on one occupied native chart."""

from electrical_response_cube_limits import physical_chart
from flint import fmpq, fmpq_mat


def psd(matrix, strict=False):
    current = fmpq_mat(matrix)
    n = current.nrows()
    for i in range(n):
        pivot = current[i, i]
        if pivot < 0 or (strict and not pivot):
            return False
        if not pivot:
            if any(current[i, j] for j in range(i + 1, n)):
                return False
            continue
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                current[j, k] -= current[j, i] * current[i, k] / pivot
    return True


def identity(size):
    return fmpq_mat([[int(i == j) for j in range(size)] for i in range(size)])


def sum_matrices(matrices, size):
    result = fmpq_mat(size, size)
    for matrix in matrices:
        result += matrix
    return result


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def fit_linear_nuisance(signs, discrepancy):
    targets = fmpq_mat([list(row) for row in signs])
    nuisance = fmpq_mat(
        [[z, *(z * a for a in row)] for row, z in zip(signs, discrepancy)]
    )
    weighted = fmpq_mat(
        [
            [(z * z - 1) * nuisance[i, j] for j in range(nuisance.ncols())]
            for i, z in enumerate(discrepancy)
        ]
    )
    normal = weighted.transpose() * nuisance
    assert psd(normal, strict=True)
    coefficient = normal.solve(weighted.transpose() * targets)
    fitted = targets - nuisance * coefficient
    assert weighted.transpose() * fitted == fmpq_mat(nuisance.ncols(), targets.ncols())
    return [
        [fitted[i, j] for j in range(fitted.ncols())] for i in range(fitted.nrows())
    ]


def audit(
    name, signs, mismatch, vectors, upper_numerators, first_positive, power_degree=None
):
    size, degree = len(vectors[0]), len(signs[0])
    leaves = []
    for z, row in zip(mismatch, vectors):
        column = fmpq_mat([[x] for x in row])
        leaves.append((column * column.transpose()) * fmpq(1 - z * z, degree))
    loss = -sum_matrices(leaves, size)
    assert psd(loss - 2 * identity(size), strict=True)
    inverse = loss.inv()
    positive_depths = []
    for depth in range(degree + 1):
        blocks = {}
        for sign, leaf in zip(signs, leaves):
            prefix = sign[:depth]
            blocks[prefix] = blocks.get(prefix, fmpq_mat(size, size)) + leaf
        any_positive = any(not psd(-matrix) for matrix in blocks.values())
        if any_positive:
            positive_depths.append(depth)
        response = sum_matrices(
            (matrix * inverse * matrix for matrix in blocks.values()), size
        )
        bound = fmpq(upper_numerators[depth], 1000)
        assert psd(loss * bound - response)
        if power_degree is not None:
            moments = [0] * (2 * power_degree + 1)
            for matrix in blocks.values():
                transfer = inverse * matrix
                current = transfer
                for j in range(len(moments)):
                    moments[j] += trace(current)
                    current *= transfer
            hankel = fmpq_mat(
                [
                    [moments[i + j] for j in range(power_degree + 1)]
                    for i in range(power_degree + 1)
                ]
            )
            assert psd(-hankel, strict=bool(depth))
    assert min(positive_depths) == first_positive
    weights = [trace(inverse * leaf * inverse * leaf) for leaf in leaves]
    native_mass = sum(w for w, z in zip(weights, mismatch) if z == 0) / sum(weights)
    assert native_mass < fmpq(1, 10**8)
    print(
        f"{name}: response upper multiples {tuple(v / 1000 for v in upper_numerators)}, "
        f"first positive prefix depth {first_positive}, native fallback mass {float(native_mass):.9g}"
    )
    if power_degree is not None:
        print(
            f"failed spectral Hankel certificates through polynomial degree {power_degree} at all depths"
        )


def main():
    signs, raw, prime = physical_chart()
    mismatch = [value - prime for value in raw]
    audit("physical", signs, mismatch, signs, (1000, 863, 826, 709, 559, 402), 4)
    audit(
        "affine",
        signs,
        mismatch,
        [(1, *row) for row in signs],
        (1000, 1000, 910, 755, 589, 432),
        4,
    )
    optimal = fit_linear_nuisance(signs, mismatch)
    audit(
        "optimized signed fit",
        signs,
        mismatch,
        optimal,
        (1000, 995, 785, 624, 543, 519),
        3,
        power_degree=4,
    )


if __name__ == "__main__":
    main()
