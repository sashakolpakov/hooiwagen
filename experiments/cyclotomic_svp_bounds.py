"""Compare cyclotomic short-word searches with independent exact Gram enumeration."""

from fractions import Fraction
from itertools import product
from math import ceil, floor, gcd, lcm, prod

from sympy import Matrix, Poly, Rational, cyclotomic_poly, diag, eye, factorint
from sympy import mobius, symbols, totient, zeros

from fourier_square_candidates import field_roots
from nonfree_minima import enumerate_ball


def ring_data(conductor):
    variable = symbols("z")
    polynomial = Poly(cyclotomic_poly(conductor, variable), variable)
    degree = polynomial.degree()
    rotation = zeros(degree)
    for j in range(degree - 1):
        rotation[j + 1, j] = 1
    rotation[:, -1] = Matrix([-polynomial.nth(i) for i in range(degree)])

    def root_trace(exponent):
        order = conductor // gcd(conductor, exponent)
        return mobius(order) * degree // totient(order)

    gram = Matrix(degree, degree, lambda i, j: root_trace(i - j))
    assert rotation.T * gram * rotation == gram
    return rotation, gram


def signed_roots(conductor, rank, rotation):
    degree = rotation.rows
    positive = eye(degree)[:, 0]
    roots = set()
    for _ in range(conductor):
        word = tuple(map(int, positive))
        for j in range(rank):
            atom = (0,) * (degree * j) + word + (0,) * (degree * (rank - 1 - j))
            roots.update((atom, tuple(-x for x in atom)))
        positive = rotation * positive
    return sorted(roots)


def search_root_sums(atoms, gram, basis, cap, letter_bound):
    """Use nondecreasing atom indices. Longer prefixes can cancel in the field."""
    dimension = gram.rows
    inverse_basis = basis.inv()
    atom_matrix = Matrix(atoms)
    pairings = (atom_matrix * gram * atom_matrix.T).tolist()
    pairings = [list(map(int, row)) for row in pairings]
    short_ambient = set()
    chosen = []

    def visit(start, score):
        if 0 < score <= cap:
            short_ambient.add(tuple(sum(atoms[i][j] for i in chosen)
                                    for j in range(dimension)))
        if len(chosen) == letter_bound:
            return
        for i in range(start, len(atoms)):
            row = pairings[i]
            cost = row[i] + 2 * sum(row[j] for j in chosen)
            chosen.append(i)
            visit(i, score + cost)
            chosen.pop()

    visit(0, 0)
    words = set()
    for word in short_ambient:
        coordinates = inverse_basis * Matrix(word)
        if all(x.is_Integer for x in coordinates):
            words.add(tuple(map(int, coordinates)))
    return words


def exact_ball(gram, cap):
    written = [list(map(int, row)) for row in gram.tolist()]
    points, _ = enumerate_ball(written, cap)
    return set(points)


def check_module(conductor, weights, basis, cap):
    rotation, trace_gram = ring_data(conductor)
    degree = rotation.rows
    rank = len(weights)
    gram = diag(*(w * trace_gram for w in weights))
    action = basis.inv() * diag(*([rotation] * rank)) * basis
    assert all(x.is_Integer for x in action)
    lower_scale = degree * min(weights)
    energy_bound = Fraction(cap, lower_scale)
    factor = prod(Fraction(2 * (p - 1), p) for p in factorint(conductor))
    letter_bound = floor(factor * energy_bound)
    atoms = signed_roots(conductor, rank, rotation)
    words = search_root_sums(atoms, gram, basis, cap, letter_bound)

    lattice_gram = basis.T * gram * basis
    assert words == exact_ball(lattice_gram, cap) and words
    energies = [(Matrix(v).T * lattice_gram * Matrix(v))[0] for v in words]
    minimum = min(energies)
    assert not exact_ball(lattice_gram, minimum - 1)
    print(f"m={conductor} rank={rank} index={abs(basis.det())} "
          f"letters={letter_bound} cap={cap} minimum={minimum} "
          f"minimizers={energies.count(minimum)} in_ball={len(words)}")


def evaluation_kernel(conductor, rank, prime, root):
    rotation, _ = ring_data(conductor)
    degree = rotation.rows
    residues = [pow(root, j, prime) for _ in range(rank) for j in range(degree)]
    basis = eye(rank * degree)
    basis[0, 0] = prime
    for j in range(1, len(residues)):
        basis[0, j] = -residues[j] % prime
    return basis


def clustered_ball(conductor, rank, energy_bound, letter_bound):
    """Yield the ambient points reached at each length using small-order ratios."""
    rotation, _ = ring_data(conductor)
    degree = rotation.rows
    group_order = lcm(2, conductor)
    generator = rotation if conductor % 2 == 0 else -rotation
    powers = []
    root = eye(degree)[:, 0]
    for _ in range(group_order):
        powers.append(tuple(map(int, root)))
        root = generator * root

    ratio_exponents = []
    traces = []
    for exponent in range(group_order):
        order = group_order // gcd(group_order, exponent)
        phi = int(totient(order))
        traces.append(int(mobius(order)) * degree // phi)
        if phi <= letter_bound**2:
            ratio_exponents.append(exponent)

    alphabet = range(rank * group_order)
    frontier = {(): 0}
    for _ in range(letter_bound):
        successors = {}
        for word, starts in frontier.items():
            relatives = set()
            for atom in word:
                slot, exponent = divmod(atom, group_order)
                relatives.update(slot * group_order + (exponent + e) % group_order
                                 for e in ratio_exponents)
            choices = alphabet if starts < ceil(energy_bound) else relatives
            for atom in choices:
                new_starts = starts + int(atom not in relatives)
                child = tuple(sorted((*word, atom)))
                if new_starts < successors.get(child, letter_bound + 1):
                    successors[child] = new_starts
        frontier = successors
        points = set()
        for word in frontier:
            slots = [divmod(atom, group_order) for atom in word]
            trace = sum(traces[(u - v) % group_order] for i, u in slots for j, v in slots
                        if i == j)
            if 0 < trace <= degree * energy_bound:
                coordinates = [0] * (rank * degree)
                for i, u in slots:
                    for j, value in enumerate(powers[u]):
                        coordinates[i * degree + j] += value
                points.add(tuple(coordinates))
        yield points


def check_clusters():
    conductor = 35
    rotation, gram = ring_data(conductor)
    levels = list(clustered_ball(conductor, rank=1, energy_bound=2, letter_bound=3))
    points = set.union(*levels)
    direct = exact_ball(gram, 2 * rotation.rows)
    assert points == direct
    one = eye(rotation.rows)[:, 0]
    three_letters = tuple((eye(rotation.rows) + rotation**5 + rotation**10) * one)
    assert three_letters in levels[2] and three_letters not in levels[0] | levels[1]
    assert (Matrix(three_letters).T * gram * Matrix(three_letters))[0] == 2 * rotation.rows
    admissible = sum(int(totient(70 // gcd(70, j))) <= 9 for j in range(70))
    print(f"m=35 trace_cap=48 unrestricted_starts=2 letters=3 "
          f"allowed_ratios={admissible}/70 in_ball={len(points)}")


def check_shifted_moments(cap):
    # G has primitive integer content. The moments of v^2 / 5 share one
    # fractional part because all entries of the trace matrix are -1 mod 5.
    conductor = 5
    _, gram = ring_data(conductor)
    degree = gram.rows
    assert gram == 5 * eye(degree) - Matrix.ones(degree)
    energy_bound = Fraction(cap, conductor)
    candidates = []
    for residue in range(conductor):
        shift = Fraction(residue, conductor)
        digits = [Rational(shift + j) for j in range(ceil(-energy_bound - shift),
                                                      floor(energy_bound - shift) + 1)]
        candidates.extend(product(digits, repeat=degree))
    inverse_trace = gram.inv()
    tags = [inverse_trace * Matrix(moments) for moments in candidates]
    factor = eye(degree)[:, 0] / conductor
    roots = field_roots(tags, factor, conductor=conductor)
    words = {tuple(map(int, r)) for r in roots
             if all(x.is_Integer for x in r) and 0 < (r.T * gram * r)[0] <= cap}
    assert words == exact_ball(gram, cap)
    print(f"m=5 scale=5 trace_cosets=5 cap={cap} moment_tuples={len(tags)} "
          f"in_ball={len(words)}")


if __name__ == "__main__":
    check_module(8, [1], evaluation_kernel(8, 1, 17, 2), 20)
    check_module(9, [1, 2], evaluation_kernel(9, 2, 19, 4), 18)
    rotation, _ = ring_data(15)
    check_module(15, [1], eye(rotation.rows) - rotation**3, 20)
    check_clusters()
    check_shifted_moments(3)
    check_shifted_moments(4)
