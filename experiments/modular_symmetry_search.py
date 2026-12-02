"""Search bounded words using a tree of comparisons on their evaluations mod p."""

from itertools import product
from math import isqrt

from chart_candidate_basis import Ring, candidate_basis


def affine(ring, coefficients):
    polynomial = ring.scale(ring.one, coefficients[0])
    for i, coefficient in enumerate(coefficients[1:]):
        exponent = tuple(int(i == j) for j in range(ring.n))
        polynomial = ring.add(polynomial, {exponent: coefficient})
    return polynomial


def consistent(rows, variables, p):
    """Solve the affine equations, whose last column is the right-hand side."""
    basis = {}
    for row in rows:
        row = [value % p for value in row]
        for col in range(variables):
            if not row[col]:
                continue
            if col not in basis:
                inverse = pow(row[col], -1, p)
                basis[col] = [(value * inverse) % p for value in row]
                break
            multiple = row[col]
            row = [(a - multiple * b) % p for a, b in zip(row, basis[col])]
        else:
            if row[-1]:
                return False
    return True


def root_values(word, roots, p):
    return tuple(sum(value * pow(root, i, p) for i, value in enumerate(word)) % p
                 for root in roots)


def on_edges(values, edges, variables, p):
    rows = []
    for source, target, multiplier, error in edges:
        constant = multiplier[0] * values[source] + error[0]
        row = [a * values[source] + b for a, b in zip(multiplier[1:], error[1:])]
        rows.append(row + [values[target] - constant])
    return consistent(rows, variables, p)


def search(roots, p, budget, variables, edges):
    """Roots are ordered cyclically. All vertices must be reachable from root 0."""
    ring = Ring(p, variables)
    values = {0: {}}
    for _ in range(len(roots)):
        for source, target, multiplier, error in edges:
            if source in values and target not in values:
                values[target] = ring.add(ring.mul(affine(ring, multiplier), values[source]),
                                          affine(ring, error))
    if len(values) != len(roots):
        raise ValueError("a new component needs a seed variable")
    images = []
    for i in range(len(roots)):
        coefficient = {}
        for j, root in enumerate(roots):
            coefficient = ring.add(coefficient, ring.scale(values[j], pow(root, -i, p)))
        images.append((ring.scale(coefficient, pow(len(roots), -1, p)), ring.one))
    alphabet = tuple(range(-isqrt(budget), isqrt(budget) + 1))
    records = candidate_basis(ring, images, [alphabet] * len(roots))
    found = set()
    for _, word in records:
        if not 0 < sum(x*x for x in word) <= budget:
            continue
        evaluated = root_values(word, roots, p)
        if evaluated[0] == 0 and on_edges(evaluated, edges, variables, p):
            found.add(word)
    return found, len(records)


def replay():
    n, p, omega = 4, 17, 2
    h = omega * omega % p
    roots = tuple(omega * pow(h, j, p) % p for j in range(n))
    # The two comparisons share the same unknown error magnitude z.
    # Triples encode the constant, the multiplier parameter t, and z.
    one_step = [(j, (j + 1) % n, (0, 1, 0), (0, 0, 1)) for j in range(n)]
    def two_steps(scale):
        return [(j, (j + 2) % n, (h*h, 0, 0), (0, 0, scale)) for j in range(n)]

    budget = 5
    alphabet = range(-isqrt(budget), isqrt(budget) + 1)
    native_words = {}
    for word in product(alphabet, repeat=n):
        if 0 < sum(x*x for x in word) <= budget:
            values = root_values(word, roots, p)
            if values[0] == 0:
                native_words[word] = values
    minimum = min(sum(x*x for x in word) for word in native_words)
    assert minimum == 5
    for scale in (1 + h, 2):
        long_edges = two_steps(scale)
        edges = long_edges + one_step
        found, basis_size = search(roots, p, budget, 2, edges)
        expected = {word for word, values in native_words.items()
                    if on_edges(values, edges, 2, p)}
        assert found == expected
        word = (-2, 1, 0, 0)
        assert on_edges(native_words[word], one_step, 2, p)
        assert on_edges(native_words[word], long_edges, 2, p)
        if scale == 1 + h:
            assert found == {word, tuple(-x for x in word)}
        else:
            assert not found
        print(f"scale={scale}, final basis={basis_size}, verified words={sorted(found)}")
    print(f"PASS, exhaustive native minimum={minimum}, minimizers={len(native_words)}")


if __name__ == "__main__":
    replay()
