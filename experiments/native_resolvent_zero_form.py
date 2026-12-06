"""Acquire directions from a deeper native ideal's LLL rows at degree eight."""

from collections import defaultdict
from math import isqrt, lcm

from flint import fmpq_poly, fmpz_mat
from folded_anchor_windows import native_basis, reduce_rows
from native_parametric_direction_lift import short_vectors

N, P, OMEGA, M, K = 8, 10193, 3604, 2, 4
X = fmpq_poly([0, 1])
THETA = pow(OMEGA, K, P)
FIBER = tuple(pow(OMEGA, 1 + 2 * M * j, P) for j in range(K))
READING_CAP = 8


def energy(word):
    return sum(c * c for c in word)


def evaluate(word, root, modulus):
    return sum(c * pow(root, j, modulus) for j, c in enumerate(word)) % modulus


def lifted_root(root, depth):
    q = P
    derivative_inverse = pow(N * pow(root, N - 1, P), -1, P)
    for _ in range(1, depth):
        root += q * ((-(pow(root, N, q * P) + 1) // q) * derivative_inverse % P)
        q *= P
    assert pow(root, N, q) == q - 1
    return root


def kernel_basis(constraints, physical_dimension):
    matrix = fmpz_mat(constraints)
    normal, transform = matrix.hnf(transform=True)
    basis = [
        row[:physical_dimension]
        for row, image in zip(transform.tolist(), normal.tolist())
        if not any(image)
    ]
    return [list(map(int, row)) for row in fmpz_mat(basis).lll().tolist()]


def parameter_lattice(residue):
    coordinates = [1, THETA, -residue % P, -residue * THETA % P]
    return kernel_basis([[c] for c in [*coordinates, -P]], 4)


def native_field_line(word):
    columns = (word, (word * X**K) % (X**N + 1))
    generators = []
    for poly in columns:
        den = lcm(*(int(poly[j].denominator) for j in range(N)))
        generators.append([int(den * poly[j]) for j in range(N)])
    kernel, dimension = fmpz_mat(generators).nullspace()
    assert dimension == N - M
    constraints = [
        [int(kernel[i, j]) for j in range(dimension)] + [pow(OMEGA, i, P)]
        for i in range(N)
    ]
    constraints.append([0] * dimension + [-P])
    return kernel_basis(constraints, N)


def slots(word):
    return [(word[j], word[j + K]) for j in range(K)]


def annihilator_rows(donor):
    components = slots(donor)
    constraints = components + [(-im, re) for re, im in components]
    return short_vectors(kernel_basis(constraints, N), READING_CAP, False)


def valuations(word):
    result = []
    for root in FIBER:
        value = evaluate(word, lifted_root(root, 3), P**3)
        e = 0
        while e < 3 and value % P == 0:
            value //= P
            e += 1
        result.append(e)
    return tuple(result)


def extract_parameter(word, row):
    physical = fmpq_poly(list(word))
    gauss = X**2 + 1
    weights = [fmpq_poly([row[j], row[j + K]]) for j in range(K)]
    columns = [physical, (physical * X) % (X**N + 1)]
    return [
        sum(
            (
                weight * fmpq_poly([column[j], column[j + K]])
                for j, weight in enumerate(weights)
            ),
            fmpq_poly(),
        )
        % gauss
        for column in columns
    ]


def inverse_profiles(cap):
    profiles = []
    nodes = 0
    for root in FIBER:
        residue = pow(root, -1, P)
        pairs, seen = short_vectors(parameter_lattice(residue), cap, False)
        nodes += seen
        directions = set()
        for pair in sorted(pairs, key=energy):
            u0, u1, v0, v1 = pair
            u, v = u0 + u1 * X**K, v0 + v1 * X**K
            if not v:
                key = None
            else:
                gcd, inverse, _ = v.xgcd(X**N + 1)
                assert gcd == 1
                key = str(u * inverse % (X**N + 1))
            if key in directions:
                continue
            directions.add(key)
            gcd, inverse, _ = (v - u * X).xgcd(X**N + 1)
            assert gcd == 1
            profiles.append((root, pair, inverse))
    return profiles, nodes


def solve():
    incumbent = reduce_rows(native_basis(N, P, OMEGA), 0.99)
    cap = min(map(energy, incumbent))
    donors = reduce_rows(native_basis(N, P**2, lifted_root(OMEGA, 2)), 0.99)
    assert P**2 > cap ** (N // 2)
    parameter_cap = 2 * cap * READING_CAP
    inverses, parameter_nodes = inverse_profiles(parameter_cap)
    result = set()
    by_root = defaultdict(set)
    nodes_by_root = defaultdict(int)
    witness = None
    lines = child_nodes = row_nodes = 0
    for donor in donors:
        assert evaluate(donor, lifted_root(OMEGA, 2), P**2) == 0
        # The lower q-content is zero, because one upper coordinate is a unit.
        if all(evaluate(donor, root, P) == 0 for root in FIBER):
            continue
        assert sum(valuations(donor)) >= 2
        rows, visited = annihilator_rows(donor)
        row_nodes += visited
        if not rows:
            continue
        for root, pair, inverse in inverses:
            profile = (fmpq_poly(list(donor)) * inverse) % (X**N + 1)
            words, nodes = short_vectors(native_field_line(profile), cap, False)
            child_nodes += nodes
            lines += 1
            result.update(words)
            by_root[root].update(words)
            nodes_by_root[root] += nodes
            if witness is not None:
                continue
            for word in words:
                for row in rows:
                    x, y = extract_parameter(word, row)
                    if not (x or y):
                        continue
                    u, v = fmpq_poly(list(pair[:M])), fmpq_poly(list(pair[M:]))
                    assert (x * v - y * u) % (X**2 + 1) == 0
                    witness = (tuple(donor), root, pair, word, row)
                    break
                if witness is not None:
                    break
    root_counts = [(root, len(by_root[root]), nodes_by_root[root]) for root in FIBER]
    return (
        cap,
        result,
        witness,
        (row_nodes, parameter_nodes, len(inverses), lines, child_nodes),
        root_counts,
    )


def full_native_ball(cap):
    words = set()

    def visit(prefix, remaining):
        if len(prefix) == N:
            if any(prefix) and not evaluate(prefix, OMEGA, P):
                words.add(prefix)
            return
        radius = isqrt(remaining)
        for digit in range(-radius, radius + 1):
            visit((*prefix, digit), remaining - digit * digit)

    visit((), cap)
    return words


def main():
    cap, result, witness, costs, root_counts = solve()
    reference = full_native_ball(cap)
    assert cap == 11 and len(result) == 12 and len(reference) == 16
    assert result <= reference and costs == (534, 244, 4, 32, 114)
    assert root_counts == [(3604, 12, 42), (9573, 0, 24), (6589, 0, 24), (620, 0, 24)]
    print(f"Root, true words, child nodes {root_counts}")
    assert {energy(word) for word in reference} == {11}
    assert witness is not None
    donor, root, pair, word, row = witness
    print(f"degree {N}, p={P}, native root {OMEGA}, ordinary LLL cap {cap}")
    print(
        f"{costs} annihilator nodes, parameter nodes, parameter directions, field lines and field nodes"
    )
    print(
        f"{len(result)} recovered versus {len(reference)} independently audited minima"
    )
    print(f"witness {witness}")
    print(
        f"donor valuations {valuations(donor)}, returned valuations {valuations(word)}"
    )
    assert donor == (-2, -6, 0, 1, 6, 8, 0, 0)
    assert root == OMEGA and energy(pair) == 11 and energy(row) <= READING_CAP
    assert valuations(donor) == (2, 0, 0, 0) and valuations(word) == (1, 0, 0, 0)


if __name__ == "__main__":
    main()
