"""Exact full-depth signed and passive responses on an occupied native cube."""

from itertools import product

from flint import fmpq, fmpq_mat, fmpq_poly
from joint_raw_target import brute_words
from overflow_regression_cuts import first_overflow, terminal_targets


def physical_chart():
    n, prime, root, grade = 8, 113, 35, 5
    sites = (1, 3, 5, 6, 7)
    row = [(pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)]
    accepted = [
        sum(x * x for x in word)
        for word in brute_words(n, grade)
        if any(word) and sum(x * h for x, h in zip(word, row)) % prime == 0
    ]
    assert len(accepted) == 32 and min(accepted) == grade
    scale, _, edges, _, width = first_overflow(row, prime, grade, grade)
    assert scale == 1 and width == grade + 1
    state = (0, 0)
    for i, edge_row in enumerate(edges):
        destinations = {(src, a): (dst, err) for src, dst, a, err in edge_row}
        if i in sites:
            plus, minus = destinations[state, 1], destinations[state, -1]
            assert plus == (minus[0], -minus[1])
            state = plus[0]
        else:
            state, error = destinations[state, 0]
            assert error == 0
    assert state == (grade, 0) and (state, prime) in set(
        terminal_targets(edges, prime, scale)
    )
    sign_rows = list(product((-1, 1), repeat=grade))
    raw = [sum(row[i] * x for i, x in zip(sites, signs)) for signs in sign_rows]
    assert (
        raw.count(prime) == 1 and raw.count(-prime) == 1 and len(set(raw)) == len(raw)
    )
    return sign_rows, raw, prime


def signed_elimination(squares, edge, offset):
    values = [offset + d for d in squares]
    negatives = 0
    while len(values) > 1:
        pivots = [edge + value for value in values]
        assert all(pivots)
        negatives += sum(pivot < 0 for pivot in pivots)
        series = [edge * value / pivot for value, pivot in zip(values, pivots)]
        values = [series[i] + series[i + 1] for i in range(0, len(series), 2)]
    return values[0], negatives


def rational_elimination(squares, edge):
    values = [(fmpq_poly([d, 1]), fmpq_poly([1])) for d in squares]
    while len(values) > 1:
        series = [(p * edge, p + q * edge) for p, q in values]
        values = []
        for i in range(0, len(series), 2):
            a, b = series[i]
            c, d = series[i + 1]
            top = a * d + b * c
            bottom = b * d
            divisor = top.gcd(bottom)
            values.append((top // divisor, bottom // divisor))
    return values[0]


def add_edge(matrix, i, j, weight):
    matrix[i, i] += weight
    matrix[j, j] += weight
    matrix[i, j] -= weight
    matrix[j, i] -= weight


def matrix_block(matrix, rows, columns):
    return fmpq_mat([[matrix[i, j] for j in columns] for i in rows])


def passive_pilots(sign_rows, squares):
    population = len(sign_rows)
    depth = len(sign_rows[0])
    mark_count = depth + 1
    z = fmpq(1, 64 * population * mark_count)
    edge = z * z / 4
    pilot = edge / mark_count
    tree_size = 2 * population - 1
    size = tree_size + depth
    matrix = fmpq_mat(size, size)
    for child in range(1, tree_size):
        add_edge(matrix, (child - 1) // 2, child, edge)
    for leaf, (signs, d) in enumerate(zip(sign_rows, squares), start=population - 1):
        matrix[leaf, leaf] += z + d
        for j, sign in enumerate(signs):
            if sign > 0:
                add_edge(matrix, leaf, tree_size + j, pilot)
    ports = [0, *range(tree_size, size)]
    interior = range(1, tree_size)
    coupling = matrix_block(matrix, interior, ports)
    interior_form = matrix_block(matrix, interior, interior)
    outer = matrix_block(matrix, ports, ports)
    complete = outer - coupling.transpose() * interior_form.solve(coupling)
    root_c = edge * population / (population - 1)
    scales = [root_c / population, *([pilot] * depth)]
    static = [root_c, *([pilot * population / 2] * depth)]
    genuine = [
        (1, *(int(x > 0) for x in row)) for row, d in zip(sign_rows, squares) if d == 0
    ]
    max_error = fmpq(0)
    bits = []
    for i in range(mark_count):
        for j in range(mark_count):
            recovered = z * ((static[i] if i == j else 0) - complete[i, j])
            recovered /= scales[i] * scales[j]
            exact = sum(row[i] * row[j] for row in genuine)
            max_error = max(max_error, abs(recovered - exact))
            if i == 0:
                bits.append(1 if recovered > fmpq(1, 2) else 0)
    assert max_error < fmpq(1, 16) and len(genuine) == 1
    assert tuple(bits) == genuine[0]
    return tuple(2 * bit - 1 for bit in bits[1:]), max_error


def main():
    signs, raw, prime = physical_chart()
    squares = [(v - prime) ** 2 for v in raw]
    edge = fmpq(1, 16 * len(signs))
    port, negatives = signed_elimination(squares, edge, -fmpq(1, 2))
    assert port > 0 and negatives == 1
    _, symmetric = rational_elimination([v * v for v in raw], edge)
    assert symmetric.degree() == len(raw) // 2
    _, shifted = rational_elimination(squares, edge)
    recovered, error = passive_pilots(signs, squares)
    assert raw[signs.index(recovered)] == prime
    print(
        f"occupied depth 5: {negatives} negative interior pivot, positive root response"
    )
    print(
        f"reduced exact denominator degrees: {symmetric.degree()} at carry zero, {shifted.degree()} at carry {prime}"
    )
    print(
        f"one positive response recovers signs {recovered}, max entry error {float(error):.9g}"
    )


if __name__ == "__main__":
    main()
