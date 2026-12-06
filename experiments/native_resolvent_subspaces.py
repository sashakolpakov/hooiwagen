"""Lift a resolvent parameter on a native donor subspace."""

from itertools import combinations
from math import lcm

from flint import fmpq_poly, fmpz_mat
from native_resolvent_zero_form import (
    OMEGA,
    K,
    M,
    N,
    P,
    X,
    energy,
    extract_parameter,
    full_native_ball,
    kernel_basis,
    lifted_root,
    native_basis,
    parameter_lattice,
    reduce_rows,
    short_vectors,
    slots,
    valuations,
)

POLY = X**N + 1


def subspace_lattice(generators, native):
    integral = []
    for obj in generators:
        for column in (obj, obj * X**K % POLY):
            denominator = lcm(*(int(column[j].denominator) for j in range(N)))
            integral.append([int(denominator * column[j]) for j in range(N)])
    normal, codimension = fmpz_mat(integral).nullspace()
    if not codimension and not native:
        return [[int(i == j) for j in range(N)] for i in range(N)]
    constraints = [[int(normal[i, j]) for j in range(codimension)] for i in range(N)]
    if native:
        for i, row in enumerate(constraints):
            row.append(pow(OMEGA, i, P))
        constraints.append([0] * codimension + [-P])
    return kernel_basis(constraints, N)


def annihilator(basis):
    equations = []
    for word in basis:
        coordinates = slots(word)
        equations.extend(
            (
                [a for a, _ in coordinates] + [-b for _, b in coordinates],
                [b for _, b in coordinates] + [a for a, _ in coordinates],
            )
        )
    return kernel_basis(list(zip(*equations)), N)


def parameter_directions(cap):
    pairs, nodes = short_vectors(parameter_lattice(pow(OMEGA, -1, P)), cap, False)
    profiles = {}
    for pair in sorted(pairs, key=energy):
        u0, u1, v0, v1 = pair
        u, v = u0 + u1 * X**K, v0 + v1 * X**K
        if v:
            gcd, inverse, _ = v.xgcd(POLY)
            assert gcd == 1
            parameter = str(u * inverse % POLY)
        else:
            parameter = None
        if parameter not in profiles:
            gcd, inverse, _ = (v - u * X).xgcd(POLY)
            assert gcd == 1
            profiles[parameter] = pair, inverse
    return profiles.values(), nodes


def solve():
    cap = min(map(energy, reduce_rows(native_basis(N, P, OMEGA), 0.99)))
    donors = reduce_rows(native_basis(N, P**2, lifted_root(OMEGA, 2)), 0.99)
    assert P**2 > cap ** (N // 2)
    spaces = []
    for a, b in combinations(range(len(donors)), 2):
        generators = tuple(fmpq_poly(list(donors[j])) for j in (a, b))
        basis = subspace_lattice(generators, native=False)
        if len(basis) != 2 * M:
            continue
        if min(valuations(row)[0] for row in basis) < 2:
            continue
        readings = annihilator(basis)
        price = 2 * cap * max(map(energy, readings))
        spaces.append(((a, b), generators, readings, price))

    max_price = max(price for _, _, _, price in spaces)
    directions, parameter_nodes = parameter_directions(max_price)
    found = set()
    basis_only = set()
    counts = [0, 0, 0, 0]
    witness = None
    for sites, generators, readings, price in spaces:
        for pair, inverse in directions:
            if energy(pair) > price:
                continue
            candidates = tuple((g * inverse) % POLY for g in generators)
            basis = subspace_lattice(candidates, native=True)
            words, nodes = short_vectors(basis, cap, False)
            counts[0] += 1
            counts[1] += nodes
            found.update(words)
            direct = set()
            for candidate in candidates:
                direct_words, direct_nodes = short_vectors(
                    subspace_lattice([candidate], native=True), cap, False
                )
                direct.update(direct_words)
                counts[2] += 1
                counts[3] += direct_nodes
            basis_only.update(direct)
            for word in words:
                if word in direct or witness is not None:
                    continue
                u, v = fmpq_poly(list(pair[:M])), fmpq_poly(list(pair[M:]))
                extracts = [extract_parameter(word, row) for row in readings]
                assert all((a * v - b * u) % (X**M + 1) == 0 for a, b in extracts)
                if any(a or b for a, b in extracts):
                    witness = sites, pair, word

    # The simultaneous-annihilator case is covered by G itself on this fixture.
    # Every native minimum has original valuation one, verified independently.
    reference = full_native_ball(cap)
    assert all(energy(word) == cap and valuations(word)[0] == 1 for word in reference)
    assert found <= reference and basis_only <= found
    assert cap == 11 and len(reference) == len(found) == 16 and len(basis_only) == 12
    assert witness is not None and all(len(ann) == 2 * M for _, _, ann, _ in spaces)
    assert (len(spaces), max_price, len(directions), parameter_nodes) == (
        26,
        4026,
        1242,
        7897,
    )
    assert counts == [25992, 130194, 51984, 156078]
    print(f"Original cap {cap}; {len(spaces)} saturated rank-two donor spaces")
    print(
        f"Parameter cap {max_price}; {len(directions)} directions and {parameter_nodes} nodes"
    )
    print(f"Subspace and individual-line calls and nodes {counts}")
    print(
        f"{len(found)} verified minima, {len(basis_only)} from basis lines; witness {witness}"
    )


if __name__ == "__main__":
    solve()
