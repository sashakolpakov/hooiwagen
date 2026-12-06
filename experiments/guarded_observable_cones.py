"""Exact positivity of a finite signed digit law by observable prefix cones."""

from fractions import Fraction
from math import isqrt, prod

from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpq_mat
from guarded_carry_moments import translation
from guarded_walsh_selection import START, audit_language, digit_graph
from walsh_interaction_envelope import Tape
from z3 import Real, RealVal, SolverFor, Sum, sat, unsat


def compile_moments(graph, sink, polynomial):
    order = len(polynomial) - 1
    size = order + 1
    states = [sorted(layer) for layer in graph] + [[sink]]
    matrices = []
    for i, layer in enumerate(graph):
        current, following = states[i : i + 2]
        output = {node: j for j, node in enumerate(following)}
        pair = [fmpq_mat(size * len(current), size * len(following)) for _ in range(2)]
        for j, node in enumerate(current):
            for head, digit, weight in layer[node]:
                matrix = pair[int(digit < 0)]
                for a, coefficients in enumerate(translation(weight, order)):
                    for b, coefficient in enumerate(coefficients):
                        row, column = size * j + b, size * output[head] + a
                        matrix[row, column] += coefficient
        matrices.append(pair)
    initial = [0] * (size * len(states[0]))
    initial[size * states[0].index(START)] = 1
    return matrices, fmpq_mat([initial]), fmpq_mat([[c] for c in polynomial])


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [
        next(j for j in range(matrix.ncols()) if reduced[i, j]) for i in range(rank)
    ]


def select(matrix, rows, columns):
    return fmpq_mat([[matrix[i, j] for j in columns] for i in rows])


def fractions(matrix):
    return tuple(
        tuple(Fraction(int(v.p), int(v.q)) for v in row) for row in matrix.tolist()
    )


def observable(matrices, initial, terminal):
    compressed = []
    basis = terminal
    ranks = [basis.ncols()]
    for pair in reversed(matrices):
        left, right = (matrix * basis for matrix in pair)
        joined = fmpq_mat(
            [a + b for a, b in zip(left.tolist(), right.tolist(), strict=True)]
        )
        columns = pivots(joined)
        if not columns:
            return None, (), ()
        basis = select(joined, range(joined.nrows()), columns)
        rows = pivots(basis.transpose())
        inverse = select(basis, rows, range(len(columns))).inv()
        compressed.append(
            tuple(
                fractions(inverse * select(matrix, rows, range(matrix.ncols())))
                for matrix in (left, right)
            )
        )
        ranks.append(len(columns))
    return (
        list(reversed(compressed)),
        fractions(initial * basis)[0],
        tuple(reversed(ranks)),
    )


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def conic_membership(point, others):
    if len(point) <= 2:
        for other in others:
            pivot = next(i for i, value in enumerate(other) if value)
            scale = point[pivot] / other[pivot]
            if scale >= 0 and all(a == scale * b for a, b in zip(point, other)):
                return True
        if len(point) == 2:
            for j, left in enumerate(others):
                for right in others[:j]:
                    delta = determinant(left, right)
                    if (
                        delta
                        and determinant(point, right) / delta >= 0
                        and determinant(left, point) / delta >= 0
                    ):
                        return True
        return False
    if not others:
        return False
    weights = [Real(f"weight{i}") for i in range(len(others))]
    solver = SolverFor("QF_LRA")
    solver.add(*(w >= 0 for w in weights))
    for coordinate, value in enumerate(point):
        solver.add(
            Sum([w * RealVal(str(row[coordinate])) for w, row in zip(weights, others)])
            == RealVal(str(value))
        )
    result = solver.check()
    assert result in (sat, unsat)
    if result == sat:
        model = solver.model()
        values = [model.eval(w, model_completion=True) for w in weights]
        rational = [
            Fraction(v.numerator_as_long(), v.denominator_as_long()) for v in values
        ]
        assert all(v >= 0 for v in rational)
        assert all(
            dot(rational, column) == value
            for column, value in zip(zip(*others, strict=True), point, strict=True)
        )
    return result == sat


def reduce_cone(candidates):
    distinct = {}
    for point, word in candidates:
        if any(point):
            distinct.setdefault(point, word)
    retained = list(distinct.items())
    i = calls = 0
    while i < len(retained):
        point, _ = retained[i]
        calls += 1
        if conic_membership(
            point, [other for j, (other, _) in enumerate(retained) if j != i]
        ):
            retained.pop(i)
        else:
            i += 1
    return retained, calls


def forward_product(row, matrix):
    return tuple(dot(row, column) for column in zip(*matrix, strict=True))


def frontier(matrices, initial, cap, backwards):
    order = range(len(matrices) - 1, -1, -1) if backwards else range(len(matrices))
    start = len(matrices) if backwards else 0
    widths = {start: [(initial, 0)]}
    count = 0
    for i in order:
        before, after = (i + 1, i) if backwards else (i, i + 1)
        candidates = []
        for vector, word in widths[before]:
            for bit, matrix in enumerate(matrices[i]):
                result = (
                    tuple(dot(row, vector) for row in matrix)
                    if backwards
                    else forward_product(vector, matrix)
                )
                candidates.append((result, word | bit << i))
        kept, calls = reduce_cone(candidates)
        count += calls
        if len(kept) > cap:
            break
        widths[after] = kept
    return widths, count


def solve(matrices, initial, terminal, cap):
    compressed, start, ranks = observable(matrices, initial, terminal)
    if compressed is None:
        return None, ()  # the law is identically zero
    prefixes, f_calls = frontier(compressed, start, cap, False)
    suffixes, s_calls = frontier(compressed, (Fraction(1),), cap, True)
    common = prefixes.keys() & suffixes.keys()
    if not common:
        raise ValueError("the priced prefix and suffix frontiers did not meet")
    cut = min(
        common,
        key=lambda i: (len(prefixes[i]) * len(suffixes[i]), abs(2 * i - len(matrices))),
    )
    answer = None
    for left, a in prefixes[cut]:
        for right, b in suffixes[cut]:
            if dot(left, right) > 0:
                answer = a | b
                break
        if answer is not None:
            break
    metrics = (
        ranks,
        sorted((i, len(v)) for i, v in prefixes.items()),
        sorted((i, len(v)) for i, v in suffixes.items()),
        cut,
        f_calls + s_calls,
    )
    return answer, metrics


def dense_cube():
    n = 40
    primes = []
    q = 3
    while len(primes) < n:
        if all(q % d for d in range(2, isqrt(q) + 1)):
            primes.append(q)
        q += 2
    total = prod(primes)
    unit = fmpq_mat([[1, 0], [0, 1]])
    matrices = [(unit, fmpq_mat([[p, 0], [0, 1]])) for p in primes]
    tag, metrics = solve(matrices, fmpq_mat([[1, 1]]), fmpq_mat([[1], [1 - total]]), 6)
    assert tag == 2**n - 1
    ranks, prefixes, suffixes, cut, calls = metrics
    assert max(ranks) == 2
    assert max(k for _, k in prefixes + suffixes) <= 2
    print(
        f"dense cube n={n} full Walsh support=2^{n} peak cone=2 "
        f"cut={cut} conic_tests={calls} verified_mass=1"
    )


def native(modulus, cap):
    p, root, grade = 97, 8, 4
    powers = [pow(root, j, p) for j in range(8)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    graph, sink = digit_graph(raw, grade, modulus, 0, 0, 0)
    polynomial = (1, 0, -1)
    tag, metrics = solve(*compile_moments(graph, sink, polynomial), cap)
    assert tag is not None
    rank, prefix_widths, suffix_widths, cut, calls = metrics
    tape = Tape(graph, sink, range(8), polynomial)
    word = ()
    for _ in graph:
        for digit in range(-2, 3):
            if tape.coefficient(tag=tag, prefix=word + (digit,)) > 0:
                word += (digit,)
                break
        else:
            raise AssertionError("positive literal bin lost during physical descent")
    assert energy(word) == grade and dot(raw, word) == 0
    physical = {x for x in SplitBall(p, powers, grade).fiber(0, grade) if any(x)}
    assert word in physical and min(map(energy, physical)) == grade

    # Independent Walsh boundary audit after acquisition, not part of the solver.
    law = [0] * 256
    for digits, quotient in audit_language(graph, sink):
        bits = sum(int(x < 0) << j for j, x in enumerate(digits))
        law[bits] += 1 - quotient * quotient
    spectrum = [
        sum(value * (-1) ** (b & mask).bit_count() for b, value in enumerate(law))
        for mask in range(256)
    ]
    assert law[tag] == 1 and spectrum[0] <= 0
    assert max(map(abs, spectrum[1:])) <= -spectrum[0]
    assert all(
        any(
            value and mask & (1 << i) and mask & (1 << j)
            for mask, value in enumerate(spectrum)
        )
        for i in range(8)
        for j in range(i)
    )
    assert all(spectrum[1 << i] for i in range(8))
    print(
        f"native p={p} M={modulus} full rank complete interaction cap={cap} "
        f"cut={cut} conic_tests={calls} tag={tag} word={word}"
    )
    print(f"  observable={rank} prefixes={prefix_widths} suffixes={suffix_widths}")


def bit_graph(graph, bound):
    width = (2 * bound).bit_length()
    logical = []
    arc = 0
    for layer in graph:
        block = [{} for _ in range(width)]
        for tail, moves in layer.items():
            for head, digit, weight in moves:
                origin = tail
                arc += 1
                for j, sublayer in enumerate(block):
                    last = j + 1 == width
                    destination = head if last else (arc, 0, 0)
                    bit = (digit + bound) >> j & 1
                    sublayer.setdefault(origin, []).append(
                        (destination, -bit, weight if last else 0)
                    )
                    origin = destination
        logical.extend(block)
    return logical, width


def scan_native_grades(modulus=21, cap=32):
    p, root = 97, 8
    powers = [pow(root, j, p) for j in range(8)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    upper = min(map(energy, native_rows(p, powers)))
    examined = empty = conic_tests = 0
    for grade in range(1, upper + 1):
        max_carry = isqrt(grade * energy(raw)) // p
        for carry in range(-max_carry, max_carry + 1):
            examined += 1
            y = p * carry
            graph, sink = digit_graph(raw, grade, modulus, y, 0, 0)
            if START not in graph[0]:
                empty += 1
                continue
            bound = isqrt(grade)
            binary, width = bit_graph(graph, bound)
            q0 = y // modulus
            tag, metrics = solve(
                *compile_moments(binary, sink, (1 - q0 * q0, 2 * q0, -1)), cap
            )
            if metrics:
                conic_tests += metrics[-1]
            if tag is None:
                empty += 1
                continue
            word = tuple(
                (tag >> (width * j) & ((1 << width) - 1)) - bound
                for j in range(len(raw))
            )
            assert energy(word) == grade and dot(raw, word) == y
            assert dot(powers, word) % p == 0
            assert (
                min(
                    energy(x)
                    for x in SplitBall(p, powers, upper).fiber(0, upper)
                    if any(x)
                )
                == grade
            )
            print(
                f"native grade scan p={p} input LLL cap={upper} M={modulus} "
                f"cone_cap={cap} tested={examined} empty={empty} "
                f"conic_tests={conic_tests} certified_mu={grade} word={word}"
            )
            return
    raise AssertionError("missed the input LLL upper bound")


if __name__ == "__main__":
    dense_cube()
    native(21, 16)
    native(9, 14)
    scan_native_grades()
