"""Exact finite simulation of the coherent scalar phase-estimation circuit.

All amplitudes lie in Q(i). Sparse matrices are constructed from F_4, the
controlled scalar action, and F_4^*. This is a finite circuit check, not an
efficient factory for shortest-vector states or a universal SVP algorithm.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import json


ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))
ROOTS = (ONE, (Fraction(0), Fraction(1)),
         (Fraction(-1), Fraction(0)), (Fraction(0), Fraction(-1)))


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def conjugate(a):
    return (a[0], -a[1])


def scale(a, d):
    return (a[0] / d, a[1] / d)


def accumulate(matrix, key, value):
    value = add(matrix.get(key, ZERO), value)
    if value == ZERO:
        matrix.pop(key, None)
    else:
        matrix[key] = value


def compose(a, b):
    """Compose rectangular sparse operators; keys are (output, input)."""
    rows = defaultdict(list)
    for (k, j), value in b.items():
        rows[k].append((j, value))
    result = {}
    for (i, k), value in a.items():
        for j, other in rows[k]:
            accumulate(result, (i, j), mul(value, other))
    return result


def adjoint(a):
    return {(j, i): conjugate(value) for (i, j), value in a.items()}


def identity(d):
    return {(i, i): ONE for i in range(d)}


def sum_operators(operators):
    result = {}
    for a in operators:
        for key, value in a.items():
            accumulate(result, key, value)
    return result


def rotate(v, q):
    return tuple(z for j in range(0, len(v), 2)
                 for z in ((-v[j + 1]) % q, v[j]))


def energy(v, q):
    """Integral invariant Gram with nonzero cross terms between ring coordinates."""
    x = tuple(a if a <= q // 2 else a - q for a in v)
    u, w = x[:2], x[2:]
    return 2 * sum(a * a for a in x) + 2 * (
        u[0] * (w[0] + w[1]) + u[1] * (-w[0] + w[1]))


def main():
    q, dimension, m = 3, 4, 4
    points = tuple(product(range(q), repeat=dimension))
    index = {x: i for i, x in enumerate(points)}
    size = len(points)
    ident = identity(size)

    # F_4 on the scalar ancilla, tensored with the position identity.
    fourier = {(a * size + x, b * size + x): scale(ROOTS[(a * b) % m], 2)
               for a in range(m) for b in range(m) for x in range(size)}
    controlled = {}
    rotations = []
    for h in range(m):
        mapping = {}
        for x in points:
            y = x
            for _ in range(h):
                y = rotate(y, q)
            mapping[index[x]] = index[y]
            controlled[h * size + index[y], h * size + index[x]] = ONE
        rotations.append(mapping)

    circuit = compose(adjoint(fourier), compose(controlled, fourier))
    assert compose(adjoint(circuit), circuit) == identity(m * size)
    initial_ancilla = {(x, x): ONE for x in range(size)}
    encoded = compose(circuit, initial_ancilla)
    assert compose(adjoint(encoded), encoded) == ident

    sectors = []
    for a in range(m):
        p = {}
        for h in range(m):
            for x, y in rotations[h].items():
                accumulate(p, (y, x), scale(ROOTS[(-a * h) % m], m))
        sectors.append(p)
    assert sum_operators(sectors) == ident
    for a, p in enumerate(sectors):
        assert p == adjoint(p)
        assert {(a * size + y, x): value for (y, x), value in p.items()} == {
            key: value for key, value in encoded.items() if key[0] // size == a}
        for b, other in enumerate(sectors):
            assert compose(p, other) == (p if a == b else {})

    def translation(s):
        return {(index[tuple((a + b) % q for a, b in zip(x, s))], index[x]): ONE
                for x in points}

    s, t = (1, 0, 0, 0), (0, 0, 1, 0)
    vs, vt = translation(s), translation(t)
    vst = translation(tuple((a + b) % q for a, b in zip(s, t)))
    assert compose(vs, vt) == vst
    checked_blocks = 0
    for pa in sectors:
        for pb in sectors:
            lhs = sum_operators(compose(compose(compose(pa, vs), middle),
                                        compose(vt, pb)) for middle in sectors)
            rhs = compose(compose(pa, vst), pb)
            assert lhs == rhs
            checked_blocks += 1

    energies = [energy(x, q) for x in points]
    metric_operator = {(i, i): (Fraction(e), Fraction(0))
                       for i, e in enumerate(energies) if e}
    ground_energy = min(energies[i] for i, x in enumerate(points) if any(x))
    ground_indices = [i for i, e in enumerate(energies) if e == ground_energy]
    per_sector_ground = []
    for pa in sectors:
        assert compose(pa, metric_operator) == compose(metric_operator, pa)
        multiplicity = ZERO
        for x in ground_indices:
            multiplicity = add(multiplicity, pa.get((x, x), ZERO))
        assert multiplicity[1] == 0
        assert multiplicity[0] == Fraction(len(ground_indices), m)
        per_sector_ground.append(str(multiplicity[0]))

    witness = ground_indices[0]
    projection_norms = []
    for pa in sectors:
        norm = sum(value[0] ** 2 + value[1] ** 2
                   for (y, x), value in pa.items() if x == witness)
        assert norm == Fraction(1, m)
        projection_norms.append(str(norm))

    result = {
        "coefficient_modulus": q,
        "ring_degree": 2,
        "ring_rank": 2,
        "position_dimension": size,
        "scalar_ancilla_dimension": m,
        "circuit_dimension": m * size,
        "exact_amplitude_field": "Q(i)",
        "unitary_circuit": True,
        "all_sector_isometry": True,
        "orthogonal_sector_resolution": True,
        "checked_coherent_translation_blocks": checked_blocks,
        "metric_has_cross_terms": True,
        "metric_commutes_with_sectors": True,
        "finite_nonzero_ground_energy": ground_energy,
        "finite_ground_state_count": len(ground_indices),
        "finite_ground_multiplicities_per_sector": per_sector_ground,
        "shortest_position_projection_norms_squared": projection_norms,
        "energy_histogram": dict(sorted(Counter(energies).items())),
        "shortest_vector_state_factory_implemented": False,
        "universal_svp_solver_implemented": False,
    }
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
