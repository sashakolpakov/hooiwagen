"""Read exact central carry counts from a self-certified rational moment sensor."""

from math import comb, isqrt

from broad_native_fourier_windows import power_sums
from congruence_dither_anchors import SplitBall, dot, energy
from flint import fmpq, fmpq_mat, fmpq_poly
from guarded_carry_moments import shift, translation
from guarded_walsh_selection import START, audit_language, digit_graph

X = fmpq_poly([0, 1])


def price(poly, moments, power=0):
    assert len(poly) + power <= len(moments)
    return sum(c * moments[j + power] for j, c in enumerate(poly))


def sensor(height, order):
    # All recorded carries have absolute value at most height.
    return (1 - X**2 / height**2) ** (2 * order + 4)


def defect(poly, order):
    return poly * (1 - poly) * (1 + X**2) ** order


def central_moments(poly, moments, order):
    return tuple(
        int((price(poly, moments, j) + fmpq(1, 2)).floor())
        for j in range(2 * order + 1)
    )


def zero_selector(moments, order):
    if moments[0] == 0:
        return fmpq_poly(), 0
    for r in range(1, order + 1):
        hankel = fmpq_mat([[moments[i + j] for j in range(r)] for i in range(r)])
        tail = fmpq_mat([[-moments[i + r]] for i in range(r)])
        c = hankel.solve(tail)
        annihilator = fmpq_poly([c[i, 0] for i in range(r)] + [1])
        if price(annihilator**2, moments) == 0:
            if annihilator[0]:
                return fmpq_poly(), r
            return fmpq_poly(list(annihilator)[1:]) / annihilator[1], r
    raise ValueError("the measured central support exceeds the paid cap")


def tail_control():
    first, length = 2**128, 2**40
    height = first + length - 1
    core = {-1: 2**48, 0: 1, 1: 2**48}
    order = len(core)
    filt = sensor(height, order)
    gate = defect(filt, order)
    degree = gate.degree()
    base = power_sums(length, degree)
    moments = []
    for j in range(degree + 1):
        tail = sum(comb(j, h) * first ** (j - h) * base[h] for h in range(j + 1))
        moments.append((1 + (-1) ** j) * tail + sum(w * z**j for z, w in core.items()))
    leakage = 4 * price(gate, moments)
    assert 0 <= leakage < 1
    exact = central_moments(filt, moments, order)
    assert exact == tuple(sum(w * z**j for z, w in core.items()) for j in range(7))
    selector, support = zero_selector(exact, order)
    assert price(selector, exact) == 1 and support == order
    print(
        f"wide tails distinct={2 * length} height_bits={height.bit_length()} "
        f"moment_degree={degree} central_records={exact[0]} atoms={support} zero=1"
    )


def suffix_table(graph, sink, order):
    tables = [{} for _ in graph] + [{sink: (1,) + (0,) * order}]
    edges = 0
    for j in reversed(range(len(graph))):
        for tail, moves in graph[j].items():
            result = [0] * (order + 1)
            for head, _, step in moves:
                increment = shift(tables[j + 1][head], translation(step, order))
                result = [a + b for a, b in zip(result, increment, strict=True)]
                edges += 1
            tables[j][tail] = tuple(result)
    return tables, edges


def read_word(graph, table, filt, selector, order):
    word, tail, prefix_score = [], START, 0
    for j, layer in enumerate(graph):
        for head, digit, step in layer[tail]:
            raw = table[j + 1][head]
            data = shift(raw, translation(prefix_score + step, len(raw) - 1))
            if price(selector, central_moments(filt, data, order)) > 0:
                word.append(digit)
                tail, prefix_score = head, prefix_score + step
                break
        else:
            raise AssertionError("loss of a positive exact prefix count")
    assert prefix_score == 0
    return tuple(word)


def native_control(grade):
    p, omega, modulus = 97, 8, 79
    powers = [pow(omega, i, p) for i in range(8)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    high = p * 2**100
    gauged = raw.copy()
    gauged[0] += modulus * high
    radius = isqrt(grade * energy(raw)) // modulus
    height = high + radius
    order = 2 * radius + 1
    filt = sensor(height, order)
    gate = defect(filt, order)
    digits = [(-1, 0, 1)] + [tuple(range(-isqrt(grade), isqrt(grade) + 1))] * 7
    graph, sink = digit_graph(gauged, grade, modulus, 0, 0, 0, digits)
    table, edges = suffix_table(graph, sink, gate.degree())
    root = table[0][START]
    assert 0 <= 4 * price(gate, root) < 1
    central = central_moments(filt, root, order)
    selector, support = zero_selector(central, order)
    targets = int(price(selector, central))
    word = read_word(graph, table, filt, selector, order) if targets else None

    # Independent audit, run only after the moment-based decision and readout.
    items = list(audit_language(graph, sink))
    expected = [x for x, score in items if score == 0]
    assert len(items) == root[0] and len(expected) == targets
    assert (word in expected) if expected else word is None
    assert sum(x[0] == 0 for x, _ in items) == central[0] < root[0]
    if word is not None:
        assert energy(word) == grade and dot(raw, word) == 0
        assert word in SplitBall(p, powers, grade).fiber(0, grade)
    print(
        f"native p={p} grade={grade} M={modulus} height_bits={height.bit_length()} "
        f"paths={root[0]} core={central[0]} atoms={support} targets={targets} "
        f"edges={edges} moment_degree={gate.degree()} word={word}"
    )


if __name__ == "__main__":
    tail_control()
    native_control(3)
    native_control(4)
