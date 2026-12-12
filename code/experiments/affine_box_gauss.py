"""Exact joint trit prices on a box in the coordinates z of x = offset + basis*z.

quadratic_histogram takes inclusive bounds, pairs (row,rhs) of equations on z
modulo 3, and a symmetric Gram matrix for z^T gram z + linear*z + constant.
It returns the three integer weighted counts, indexed by the quadratic residue.
A powers dictionary marks a monomial in z. An optional (site,lo,hi) clips one
interval. The original bounds must all have lengths divisible by three.
pullback_equations and pullback_quadratic convert readings on physical x to z;
basis is stored by rows with its lattice basis vectors in the columns.
"""

from itertools import product
from math import comb, prod


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def matvec(matrix, x):
    return [dot(row, x) % 3 for row in matrix]


def pullback_equations(offset, basis, equations):
    columns = list(zip(*basis, strict=True))
    return [
        ([dot(row, col) % 3 for col in columns], (rhs - dot(row, offset)) % 3)
        for row, rhs in equations
    ]


def pullback_quadratic(offset, basis, gram, linear=None, constant=0):
    columns = list(zip(*basis, strict=True))
    linear = [0] * len(offset) if linear is None else linear
    gc = [matvec(gram, col) for col in columns]
    ga = matvec(gram, offset)
    return (
        [[dot(col, gv) % 3 for gv in gc] for col in columns],
        [(2 * dot(col, ga) + dot(col, linear)) % 3 for col in columns],
        (constant + dot(offset, ga) + dot(offset, linear)) % 3,
    )


def residue_sums(lo, hi, power):
    """Sum z^power in each residue. Finite differences cost poly(power, log width)."""
    output = []
    for residue in range(3):
        first = lo + (residue - lo) % 3
        count = max(0, (hi - first) // 3 + 1)
        values = [(first + 3 * j) ** power for j in range(power + 1)]
        total = 0
        for j in range(power + 1):
            total += values[0] * comb(count, j + 1)
            values = [values[i + 1] - values[i] for i in range(len(values) - 1)]
        output.append(total)
    return output


def linear_solver(rows, dimension):
    """RREF with a row-operation certificate. One kernel serves all right sides."""
    m = len(rows)
    matrix = [
        [x % 3 for x in row] + [int(i == j) for j in range(m)]
        for i, row in enumerate(rows)
    ]
    pivots = []
    for j in range(dimension):
        k = len(pivots)
        pivot = next((i for i in range(k, m) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        inverse = matrix[k][j]  # Both nonzero field elements are self-inverse.
        matrix[k] = [inverse * v % 3 for v in matrix[k]]
        for i in range(m):
            if i != k and matrix[i][j]:
                multiple = matrix[i][j]
                matrix[i] = [
                    (a - multiple * b) % 3 for a, b in zip(matrix[i], matrix[k])
                ]
        pivots.append(j)
    kernel = []
    for j in range(dimension):
        if j not in pivots:
            v = [0] * dimension
            v[j] = 1
            for i, pivot in enumerate(pivots):
                v[pivot] = -matrix[i][j] % 3
            kernel.append(v)
    certificates = [row[dimension:] for row in matrix]

    def particular(rhs):
        transformed = matvec(certificates, rhs)
        if any(transformed[len(pivots) :]):
            return None
        x = [0] * dimension
        for j, value in zip(pivots, transformed):
            x[j] = value
        return x

    return kernel, particular


def orthogonal_basis(kernel, gram):
    """Return (v,Gv,v^TGv), including the radical of the restricted form."""
    pool = [(v, matvec(gram, v)) for v in kernel]
    diagonal = []
    while pool:
        pivot = next((i for i, (v, gv) in enumerate(pool) if dot(v, gv) % 3), None)
        if pivot is None:
            pair = next(
                (
                    (i, j)
                    for i in range(len(pool))
                    for j in range(i)
                    if dot(pool[i][0], pool[j][1]) % 3
                ),
                None,
            )
            if pair is None:
                diagonal.extend((v, gv, 0) for v, gv in pool)
                break
            pivot, j = pair
            vi, gi = pool[pivot]
            vj, gj = pool[j]
            pool[pivot] = (
                [(a + b) % 3 for a, b in zip(vi, vj)],
                [(a + b) % 3 for a, b in zip(gi, gj)],
            )
        v, gv = pool.pop(pivot)
        d = dot(v, gv) % 3
        assert d
        diagonal.append((v, gv, d))
        for j, (w, gw) in enumerate(pool):
            multiple = dot(w, gv) * d % 3
            if multiple:
                pool[j] = (
                    [(a - multiple * b) % 3 for a, b in zip(w, v)],
                    [(a - multiple * b) % 3 for a, b in zip(gw, gv)],
                )
    return diagonal


def quadratic_histogram(
    bounds, equations, gram, linear=None, constant=0, powers=None, prefix=None
):
    n = len(bounds)
    if any(hi < lo or (hi - lo + 1) % 3 for lo, hi in bounds):
        raise ValueError("Each uncut interval must have positive length divisible by 3")
    if (
        len(gram) != n
        or any(len(row) != n for row in gram)
        or any((gram[i][j] - gram[j][i]) % 3 for i in range(n) for j in range(i))
    ):
        raise ValueError("gram must be square and symmetric modulo 3")
    if any(len(row) != n for row, _ in equations):
        raise ValueError("Wrong equation dimension")
    linear = [0] * n if linear is None else list(linear)
    if len(linear) != n:
        raise ValueError("Wrong linear term dimension")
    marks = {j: k for j, k in (powers or {}).items() if k}
    if any(not 0 <= j < n or k < 0 for j, k in marks.items()):
        raise ValueError("Invalid monomial")
    ranges = list(bounds)
    if prefix is not None:
        j, lo, hi = prefix
        if not 0 <= j < n:
            raise ValueError("Wrong prefix coordinate")
        a, b = bounds[j]
        ranges[j] = max(a, lo), min(b, hi)
        if ranges[j][0] > ranges[j][1]:
            return (0, 0, 0)
        marks.setdefault(j, 0)
    sites = sorted(marks)
    weight = [residue_sums(*ranges[j], marks[j]) for j in sites]
    uniform = prod(
        (hi - lo + 1) // 3 for j, (lo, hi) in enumerate(bounds) if j not in marks
    )
    rows = [row for row, _ in equations] + [
        [int(j == i) for i in range(n)] for j in sites
    ]
    fixed = [rhs for _, rhs in equations]
    kernel, particular = linear_solver(rows, n)
    diagonal = orthogonal_basis(kernel, gram)
    output = [0] * 3
    for digits in product(range(3), repeat=len(sites)):
        factor = uniform * prod(weights[d] for weights, d in zip(weight, digits))
        if not factor:
            continue
        anchor = particular([*fixed, *digits])
        if anchor is None:
            continue
        value = (dot(anchor, matvec(gram, anchor)) + dot(linear, anchor) + constant) % 3
        hist = [int(i == value) for i in range(3)]
        for v, gv, d in diagonal:
            t = (2 * dot(anchor, gv) + dot(linear, v)) % 3
            shifts = (0, (d + t) % 3, (d - t) % 3)
            hist = [sum(hist[(i - s) % 3] for s in shifts) for i in range(3)]
        for i in range(3):
            output[i] += factor * hist[i]
    return tuple(output)


def literal_check():
    cases = 0
    for n in (4, 8):
        bounds = [(-2, 0), *([(-1, 1)] * (n - 2)), (0, 5)]
        offset = [(-1) ** i for i in range(n)]
        basis = [
            [int(i == j) + 2 * int(j == i + 1) for j in range(n)] for i in range(n)
        ]
        gram = [
            [2 * int(i == j) + int(abs(i - j) == 1) for j in range(n)] for i in range(n)
        ]
        linear = [i % 5 - 2 for i in range(n)]
        src = [[(i + j * j) % 3 for j in range(n)] for i in (0, 1)]
        physical_equations = [(src[0], 1), (src[1], 2)]
        equations = pullback_equations(offset, basis, physical_equations)
        q = pullback_quadratic(offset, basis, gram, linear, 7)
        for powers, prefix in (
            ({}, None),
            ({0: 1, 2: 2}, None),
            ({n - 1: 3}, (n - 1, 1, 4)),
            ({0: 2, 1: 3}, (n - 1, 2, 4)),
            ({}, (1, 5, 9)),
        ):
            expected = [0, 0, 0]
            for z in product(*(range(a, b + 1) for a, b in bounds)):
                if prefix is not None and not prefix[1] <= z[prefix[0]] <= prefix[2]:
                    continue
                x = [a + dot(row, z) for a, row in zip(offset, basis)]
                if any((dot(row, x) - rhs) % 3 for row, rhs in physical_equations):
                    continue
                value = (
                    sum(x[i] * dot(gram[i], x) for i in range(n)) + dot(linear, x) + 7
                ) % 3
                expected[value] += prod(z[j] ** d for j, d in powers.items())
            assert quadratic_histogram(
                bounds, equations, *q, powers=powers, prefix=prefix
            ) == tuple(expected)
            cases += 1
    # A hyperbolic plane initially has zero diagonal. The third coordinate
    # lies in its radical, with or without a nonzero affine linear term.
    plane = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    for l in ((0, 0, 0), (0, 0, 1)):
        h = quadratic_histogram([(0, 2)] * 3, [], plane, l)
        expected = [0] * 3
        for a, b, c in product(range(3), repeat=3):
            expected[(2 * a * b + l[-1] * c) % 3] += 1
        assert h == tuple(expected)
        cases += 1
    assert quadratic_histogram([(-1, 1)], [([0], 1)], [[1]]) == (0, 0, 0)
    large = 10**40
    assert (
        sum(residue_sums(-large, large, 2))
        == large * (large + 1) * (2 * large + 1) // 3
    )
    print(
        "Complete literal comparisons",
        cases,
        "plus inconsistent-system and 134-bit interval checks",
    )


def native_large():
    n, p, omega = 64, 67073, 1266
    assert pow(omega, n, p) == p - 1
    # First coordinate is the native pivot. For every z this basis has
    # evaluation zero, determinant p, and independent columns modulo three.
    basis = [[p, *[-pow(omega, j, p) for j in range(1, n)]]]
    basis.extend([[int(i == j) for j in range(n)] for i in range(1, n)])
    offset = [p, *([0] * (n - 1))]
    gram = [[int(i == j) for j in range(n)] for i in range(n)]
    quadratic = pullback_quadratic(offset, basis, gram)
    rhs = [(5 * i * i + 1) % 3 for i in range(17)]
    physical = [
        ([int(j == i) - int(j == i + 1) for j in range(n)], b)
        for i, b in enumerate(rhs)
    ]
    equations = pullback_equations(offset, basis, physical)
    assert len(linear_solver([row for row, _ in equations], n)[0]) == 47
    bounds = [(-2, 3)] * n
    for marks, clip in (({}, None), ({23: 2, 24: 1}, (29, -2, -1))):
        h = quadratic_histogram(
            bounds, equations, *quadratic, powers=marks, prefix=clip
        )
        # Independent physical-coordinate recurrence. The first 18 entries
        # form one affine path with only x_0 mod 3 free. Outside that path
        # physical and basis coordinates coincide, so actual marked digits
        # can be inserted literally after summing over the three starts.
        expected = [0, 0, 0]
        for start in range(3):
            x = start
            score = x * x
            for b in rhs:
                x = (x - b) % 3
                score += x * x
            expected[score % 3] += 2**18
        for j in range(18, n):
            digits = (
                range(clip[1], clip[2] + 1) if clip and clip[0] == j else range(-2, 4)
            )
            expected = [
                sum(z ** marks.get(j, 0) * expected[(i - z * z) % 3] for z in digits)
                for i in range(3)
            ]
        assert h == tuple(expected)
        if not marks:
            assert sum(h) == 2**64 * 3**47
        print(
            "64D native, 17 independent equations, free unpinned degrees",
            47 - len(set(marks) | ({clip[0]} if clip else set())),
            "marks",
            marks,
            "prefix",
            clip,
            "weighted histogram",
            h,
        )


if __name__ == "__main__":
    literal_check()
    native_large()
