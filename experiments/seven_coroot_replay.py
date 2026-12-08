"""Exact supplied-root ball enumeration for the fixed glued A2 and D4 fixtures."""

import argparse
import hashlib
import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def multiply(a, b):
    return [[dot(row, col) for col in transpose(b)] for row in a]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def inverse(matrix):
    n = len(matrix)
    rows = [list(map(Fraction, row + unit)) for row, unit in zip(matrix, identity(n))]
    for i in range(n):
        pivot = next(k for k in range(i, n) if rows[k][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        c = rows[i][i]
        rows[i] = [x / c for x in rows[i]]
        for k in range(n):
            if k != i and (c := rows[k][i]):
                rows[k] = [a - c * b for a, b in zip(rows[k], rows[i])]
    return [row[n:] for row in rows]


def block_repeat(block, count):
    n = len(block)
    return [[block[i % n][j % n] if i // n == j // n else 0
             for j in range(n * count)] for i in range(n * count)]


def congruence(matrix, transform):
    return multiply(transpose(transform), multiply(matrix, transform))


def glued_input(shear):
    # First two physical coordinates per A2* block. The third is minus their sum.
    gram = block_repeat([[6, 3], [3, 6]], 6)
    roots = block_repeat([[1, 0], [-1, 1]], 6)  # columns e1-e2 and e2-e3
    readings = block_repeat([[1, -1], [1, 2]], 6)
    # h=r-s mod 3. For a0+b0+c0-c1=a1+b1+c1+c0=0, solve r_a0,r_a1.
    label_basis = identity(12)
    for site, signs in enumerate(((1, 0, 1, 0, 1, -1), (0, 1, 0, 1, 1, 1))):
        pos = 2 * site
        row = []
        for sign in signs:
            row.extend((-sign, sign))
        row[pos] = 3
        label_basis[pos] = row
    basis = multiply(inverse(readings), label_basis)
    chart = identity(12)
    if shear:
        for j in range(11):
            chart[j][j + 1] = Fraction((-1) ** j, 2)
    return congruence(gram, inverse(chart)), multiply(chart, roots), multiply(chart, basis), chart


def d4_input():
    # Central root first. The four columns also give a basis of D4.
    roots = transpose([[0, 1, -1, 0], [1, -1, 0, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    return identity(4), roots, roots, identity(4)


def integer_labels(d, budget):
    label = [0] * d

    def visit(i, left):
        if i == d:
            yield label, budget - left
            return
        bound = math.isqrt(left)
        for value in range(-bound, bound + 1):
            label[i] = value
            yield from visit(i + 1, left - value * value)

    yield from visit(0, budget)


def expected_label_counts(d, budget):
    counts = [1] + [0] * budget
    for _ in range(d):
        updated = counts.copy()
        for value in range(1, math.isqrt(budget) + 1):
            for total in range(value * value, budget + 1):
                updated[total] += 2 * counts[total - value * value]
        counts = updated
    return counts


def sparse_integer_rows(matrix):
    denom = math.lcm(*(x.denominator for row in matrix for x in row))
    rows = [[(i, int(x * denom)) for i, x in enumerate(row) if x] for row in matrix]
    return denom, rows


def apply_rows(rows, vector):
    return tuple(sum(c * vector[i] for i, c in row) for row in rows)


def rational_tuple(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def normalize_native(vector, point_denominator):
    scaled = [x * point_denominator for x in vector]
    assert all(Fraction(x).denominator == 1 for x in scaled)
    return tuple(map(int, scaled))


def enumerate_fixture(fixture, point_denominator, budget):
    gram, roots, basis, chart = fixture
    n = len(gram)
    g_roots = multiply(transpose(roots), gram)
    root_rows = transpose(roots)
    energies = [dot(row, root) for row, root in zip(g_roots, root_rows)]
    readings = [[Fraction(2, norm) * x for x in row] for norm, row in zip(energies, g_roots)]
    lattice_pairings = multiply(readings, basis)
    assert all(x.denominator == 1 for row in lattice_pairings for x in row)
    basis_inverse = inverse(basis)
    rooted_coords = transpose(multiply(basis_inverse, roots))
    assert all(all(x.denominator == 1 for x in row) and math.gcd(*map(int, row)) == 1
               for row in rooted_coords)
    lattice_gram = congruence(gram, basis)
    assert all(x.denominator == 1 for row in lattice_gram for x in row)
    assert all(lattice_gram[i][i] % 2 == 0 for i in range(n))
    root_gram = multiply(g_roots, roots)
    assert all(root_gram[i][j] <= 0 for i in range(n) for j in range(i))
    radius = min(energies)

    # Compose exact forms once. The integrality and energy tests are those on the
    # reconstructed written point, evaluated directly as forms on its readings.
    reconstruction = inverse(readings)
    pden, prows = sparse_integer_rows(reconstruction)
    mden, mrows = sparse_integer_rows(multiply(basis_inverse, reconstruction))
    tests = [row for row in mrows if any(c % mden for _, c in row)]
    energy_form = congruence(gram, reconstruction)
    eden = math.lcm(*(x.denominator for row in energy_form for x in row))
    quadratic = [(i, j, int(eden * energy_form[i][j]) * (1 if i == j else 2))
                 for i in range(n) for j in range(i + 1) if energy_form[i][j]]
    inverse_chart = inverse(chart)
    counts = [Counter() for _ in range(budget + 1)]
    ball = {}
    for label, sq in integer_labels(n, budget):
        written = apply_rows(prows, label)
        if any(sum(c * label[i] for i, c in row) % mden for row in tests):
            counts[sq]['outside_lattice'] += 1
            continue
        q_num = sum(c * label[i] * label[j] for i, j, c in quadratic)
        if q_num > radius * eden:
            counts[sq]['inside_above_radius'] += 1
            continue
        counts[sq]['accepted'] += 1
        point = tuple(Fraction(x, pden) for x in written)
        assert all(x.denominator == 1 for x in rational_tuple(basis_inverse, point))
        assert rational_tuple(readings, point) == tuple(label)
        q = Fraction(q_num, eden)
        assert q == dot(point, rational_tuple(gram, point)) and q.denominator == 1
        native = normalize_native(rational_tuple(inverse_chart, point), point_denominator)
        assert native not in ball
        ball[native] = (int(q), tuple(label))
    expected = expected_label_counts(n, budget)
    assert [sum(row.values()) for row in counts] == expected
    categories = ['outside_lattice', 'inside_above_radius', 'accepted']
    tallies = [{key: row[key] for key in categories} for row in counts]
    totals = {key: sum(row[key] for row in counts) for key in categories}
    return ball, {'dimension': n, 'verified_primitive_roots_supplied': len(energies),
                  'supplied_root_energies': list(map(int, energies)), 'tested_labels': sum(expected),
                  'counts_by_squared_label_norm_from_0': tallies, 'totals': totals}


def local_points(h, radius):
    # Enumerate integer triples z with sum h, using p*sum(z_i^2)-h^2 <= radius.
    bound = math.isqrt((radius + h * h) // 3)
    rows = []
    for z in itertools.product(range(-bound, bound + 1), repeat=3):
        if sum(z) != h:
            continue
        q = 3 * dot(z, z) - h * h
        if q <= radius:
            rows.append((q, (3 * z[0] - h, 3 * z[1] - h)))
    return rows


def glue_reference(radius):
    local = [local_points(h, radius) for h in range(3)]
    ball = {}
    codewords = 0
    for classes in itertools.product(range(3), repeat=6):
        a0, a1, b0, b1, c0, c1 = classes
        if (a0 + b0 + c0 - c1) % 3 or (a1 + b1 + c0 + c1) % 3:
            continue
        codewords += 1

        def extend(i, energy, coordinates):
            if i == 6:
                assert coordinates not in ball
                ball[coordinates] = energy
                return
            for q, x in local[classes[i]]:
                if energy + q <= radius:
                    extend(i + 1, energy + q, coordinates + x)

        extend(0, 0, ())
    diagnostics = {'class_tuples_considered': 3 ** 6, 'glued_class_tuples': codewords,
                   'local_ball_energies_by_class': [dict(sorted(Counter(q for q, _ in a).items()))
                                                    for a in local]}
    return ball, diagnostics


def d4_reference():
    result = {(0, 0, 0, 0): 0}
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.product((-1, 1), repeat=2):
            x = [0] * 4
            x[i], x[j] = a, b
            result[tuple(x)] = 2
    return result


def summarize(ball):
    minimum = min(q for q, _ in ball.values() if q)
    shell = sorted(x for x, (q, _) in ball.items() if q == minimum)
    energy_counts = Counter(q for q, _ in ball.values())
    serialized = json.dumps(sorted((list(x), q) for x, (q, _) in ball.items()),
                            separators=(',', ':')).encode()
    return {'squared_minimum': minimum, 'signed_shortest_count': len(shell),
            'ball_counts_by_squared_energy': dict(sorted(energy_counts.items())),
            'ball_sha256': hashlib.sha256(serialized).hexdigest(),
            'signed_shortest_native_numerators': shell}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    protocol = Path(__file__).with_name('seven_coroot_protocol.json')
    settings = json.loads(protocol.read_text())
    source_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    assert source_hash == settings['replay_source_sha256']
    budget = settings['squared_label_budget']
    native, native_stats = enumerate_fixture(glued_input(False), 3, budget)
    sheared, shear_stats = enumerate_fixture(glued_input(True), 3, budget)
    assert native == sheared and native_stats == shear_stats
    independent, ref_stats = glue_reference(settings['glued_case']['squared_radius'])
    assert independent == {x: q for x, (q, _) in native.items()}
    glue_summary = summarize(native)
    root_energy = native_stats['supplied_root_energies'][0]
    mu = glue_summary['squared_minimum']
    # <x^vee,alpha_i> = (alpha_i^2/x^2)*<x,alpha_i^vee>.
    nonreflecting = sum(any((v * root_energy) % mu for v in lab)
                        for q, lab in native.values() if q == mu)
    assert nonreflecting == glue_summary['signed_shortest_count']
    d4, d4_stats = enumerate_fixture(d4_input(), 1, budget)
    assert d4_reference() == {x: q for x, (q, _) in d4.items()}
    central = (0, 1, -1, 0)
    d4_summary = summarize(d4)
    record = {'protocol_sha256': hashlib.sha256(protocol.read_bytes()).hexdigest(),
              'source_sha256': source_hash, 'scope': settings['scope'],
              'glued_case': {'native': native_stats, 'rational_shear': shear_stats,
                             'identical_complete_native_and_sheared_ball': True,
                             'independent_glue_reference': ref_stats, 'identical_reference_ball': True,
                             'native_point_denominator': 3, 'nonreflecting_shortest_count': nonreflecting,
                             **glue_summary},
              'd4_case': {**d4_stats, **d4_summary, 'native_point_denominator': 1,
                          'identical_direct_D4_ball': True, 'central_root': central,
                          'central_root_readings': d4[central][1],
                          'shell_size_requiring_seven': sum(q == 2 and dot(v, v) == 7
                                                            for q, v in d4.values())}}
    assert dot(d4[central][1], d4[central][1]) == 7
    output = json.dumps(record, indent=2) + '\n'
    if args.output is None:
        print(output, end='')
    else:
        args.output.write_text(output)


if __name__ == '__main__':
    main()
