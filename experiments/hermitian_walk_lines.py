"""Recover the two conductor lines of a signed overlap graph from its path span.

Requires SymPy. The 512-word literal check runs after line acquisition.
"""

from collections import Counter
from itertools import product

from sympy import QQ, Poly, symbols


class Basis:
    def __init__(self, field, width):
        self.field = field
        self.width = width
        self.rows = {}

    def add(self, values):
        row = list(values)
        for pivot in sorted(self.rows):
            factor = row[pivot]
            if factor:
                row = [a - factor * b for a, b in zip(row, self.rows[pivot])]
        for pivot, value in enumerate(row):
            if value:
                self.rows[pivot] = [a / value for a in row]
                return True
        return False

    def kernel(self):
        result = []
        for free in range(self.width):
            if free in self.rows:
                continue
            vec = [self.field.zero] * self.width
            vec[free] = self.field.one
            for pivot in sorted(self.rows, reverse=True):
                row = self.rows[pivot]
                vec[pivot] = -sum(
                    (row[j] * vec[j] for j in range(pivot + 1, self.width)),
                    self.field.zero,
                )
            result.append(vec)
        return result


def lift(point, field):
    a, b, c, d = point  # physical pair (a+Yb, c+Yd), Y^2=Z
    Z = field.unit
    return (
        (field.one,)
        + point
        + (a * a - Z * b * b, a * c - Z * b * d, b * c - a * d, c * c - Z * d * d)
    )


class PathState:
    def __init__(self, field):
        self.basis = Basis(field, 9)
        self.records = []
        self.count = 0

    def offer(self, point):
        if self.basis.add(lift(point, self.basis.field)):
            self.records.append(point)


def signed_graph(n, k, field):
    # The physical word is (k-X)(1-X^2)h/2 for the emitted array h.
    # The constant and the four linear coordinates make the lift transform
    # linearly under addition of each edge, including after state merges.
    digits = (-1, 0, 1)
    layer = {}
    trials = 0
    for j in range(n):
        delta = [field.zero] * 4
        for shift, coeff in enumerate((k, -1, -k, 1)):
            site = j + shift
            slot = 2 * (site % 2) + ((site // 2) % 2)
            delta[slot] += coeff * field.unit ** (site // 4) / 2
        if j == 0:
            for digit in digits:
                state = PathState(field)
                state.count = 1
                state.offer(tuple(digit * a for a in delta))
                layer[(digit, digit)] = state
            continue
        next_layer = {}
        for (start, last), old in layer.items():
            for digit in digits:
                if (last == 0) == (digit == 0):
                    continue
                key = start, digit
                if key not in next_layer:
                    next_layer[key] = PathState(field)
                state = next_layer[key]
                state.count += old.count
                for rec in old.records:
                    state.offer(tuple(a + digit * b for a, b in zip(rec, delta)))
                    trials += 1
        layer = next_layer
    forms = Basis(field, 4)
    accepted = 0
    for (start, last), state in layer.items():
        if (last == 0) != (-start == 0):  # negative wrap
            accepted += state.count
            for rec in state.records:
                forms.add(lift(rec, field)[-4:])
    return forms, accepted, trials


def solve_lines(form, field):
    Z = field.unit
    A, B, C, D = form
    rotated = (D, C, -Z * B, -Z * A)
    rows = Basis(field, 4)
    assert rows.add(form) and rows.add(rotated)
    # At b=1 put a=u+Yv. The form reads A(u²-Zv²)+Bu+Cv+D.
    first, second = (form, rotated) if A else (rotated, form)
    A, B, C, D = first
    A2, B2, C2, D2 = second
    if not A:
        # Both leading terms vanish, so infinity is common. The remaining
        # affine rows are either independent or give an inconsistent pair.
        det = B * C2 - B2 * C
        points = [None]
        if det:
            points.append(((C * D2 - C2 * D) / det, (B2 * D - B * D2) / det))
        return points
    b, c, d = A * B2 - A2 * B, A * C2 - A2 * C, A * D2 - A2 * D
    if not (b or c):
        assert d
        return []

    def param(t):
        if c:
            return t, -(b * t + d) / c
        return -d / b, t

    def value(t):
        u, v = param(t)
        return A * (u * u - Z * v * v) + B * u + C * v + D

    q0 = value(field.zero)
    plus, minus = value(field.one), value(-field.one)
    q1, q2 = (plus - minus) / 2, (plus + minus) / 2 - q0
    assert q2
    T = symbols("T")
    polynomial = Poly.from_list([q2, q1, q0], T, domain=field)
    _, factors = polynomial.factor_list()
    points = []
    for factor, _ in factors:
        if factor.degree() == 1:
            leading, constant = factor.rep.to_list()
            point = param(-constant / leading)
            u, v = point
            for a, b, c, d in (first, second):
                assert not (a * (u * u - Z * v * v) + b * u + c * v + d)
            points.append(point)
    return points


def direct_check(n, k, p):
    counts = Counter()
    for parity in (0, 1):
        for signs in product((-1, 1), repeat=n // 2):
            h = [0] * n
            h[parity::2] = signs
            twice_y = [c - (h[j - 2] if j >= 2 else -h[j - 2]) for j, c in enumerate(h)]
            assert not any(v % 2 for v in twice_y)
            y = [v // 2 for v in twice_y]
            f = [k * c - (y[j - 1] if j else -y[-1]) for j, c in enumerate(y)]
            assert sum(c * pow(k, j, p) for j, c in enumerate(f)) % p == 0
            a, b = f[::2], f[1::2]
            Yb = [-b[-1]] + b[:-1]
            on_first = all(x + k * y == 0 for x, y in zip(a, b))
            on_second = all(k * x + y == 0 for x, y in zip(a, Yb))
            assert (on_first, on_second) == (parity == 0, parity == 1)
            counts[parity, sum(v * v for v in f)] += 1
    return counts


def main():
    k = 2
    X = symbols("X")
    for n in (16, 32, 64):
        field = QQ.alg_field_from_poly(Poly(X ** (n // 4) + 1, X), alias="Z")
        forms, count, trials = signed_graph(n, k, field)
        assert count == 2 ** (n // 2 + 1) and len(forms.rows) == 2
        annihilators = forms.kernel()
        assert len(annihilators) == 2
        # Only one returned relation is passed to the line extractor.
        lines = solve_lines(annihilators[0], field)
        expected = [(-k * field.one, field.zero), (field.zero, -field.one / k)]
        assert len(lines) == 2 and all(v in lines for v in expected)
        print(
            f"n={n}: {count} paths, {trials} transferred records, "
            f"Hermitian span rank {len(forms.rows)}; one learned form gives -2 and -Y/2"
        )
    counts = direct_check(16, k, 65537)
    assert all(
        [counts[parity, e] for e in (5, 15, 25, 35)] == [16, 112, 112, 16]
        for parity in (0, 1)
    )
    print("n=16 independent check per line: energy 5:16, 15:112, 25:112, 35:16")


if __name__ == "__main__":
    main()
