"""Joint balanced-half pricing in small homogenized Gaussian charts."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import isqrt

from balanced_split_shell_count import integer_ball, theta_upper
from flint import arb, ctx, fmpz_mat
from folded_anchor_windows import native_basis, reduce_rows
from native_parametric_direction_lift import short_vectors
from native_resolvent_zero_form import kernel_basis

N = 8
M = 2
K = N // M
P = 3217
OMEGA = 279
POWERS = tuple(pow(OMEGA, j, P) for j in range(N))
ZERO = (0,) * N


def energy(vector):
    return sum(x * x for x in vector)


def rotate_gaussian(vector):
    return tuple(-value for value in vector[K:]) + tuple(vector[:K])


def unit(position, sign=1):
    return tuple(sign if index == position else 0 for index in range(N))


def eval_native(word, weights=POWERS):
    return sum(x * y for x, y in zip(word, weights))


def raw_basis(left_slot, right_slot, left_offset, right_offset, scalar_copies=1):
    a = unit(left_slot)
    b = unit(right_slot)
    return (
        a + ZERO + (0, 0) * scalar_copies,
        rotate_gaussian(a) + ZERO + (0, 0) * scalar_copies,
        ZERO + b + (0, 0) * scalar_copies,
        ZERO + rotate_gaussian(b) + (0, 0) * scalar_copies,
        left_offset + right_offset + (1, 0) * scalar_copies,
        rotate_gaussian(left_offset)
        + rotate_gaussian(right_offset)
        + (0, 1) * scalar_copies,
    )


def split_charts():
    for a, b, c, d in permutations(range(K)):
        for high_a, high_b, sign_a, sign_b in product((0, K), (0, K), (-1, 1), (-1, 1)):
            yield raw_basis(a, b, unit(c + high_a, sign_a), unit(d + high_b, sign_b))


def native_pair_basis(rows, prime=P, weights=POWERS):
    residues = [
        eval_native(row[:N], weights) - eval_native(row[N : 2 * N], weights)
        for row in rows
    ]
    assert any(x % prime for x in residues)
    lattice = kernel_basis([[c] for c in [*residues, -prime]], len(rows))
    assert abs(int(fmpz_mat(lattice).det())) == prime
    mapped = fmpz_mat(lattice) * fmpz_mat(rows)
    assert mapped.rank() == len(rows)
    return [list(map(int, row)) for row in mapped.lll().tolist()]


def reference_ball(cap, prime=P, weights=POWERS):
    def visit(prefix, residual):
        if len(prefix) == N:
            if any(prefix) and eval_native(prefix, weights) % prime == 0:
                yield prefix
            return
        d = isqrt(residual)
        for value in range(-d, d + 1):
            yield from visit((*prefix, value), residual - value * value)

    return set(visit((), cap))


def gram_components(points):
    g = fmpz_mat(points) * fmpz_mat(points).transpose()
    remaining = set(range(len(points)))
    while remaining:
        active = [remaining.pop()]
        for i in active:
            adjacent = {j for j in remaining if g[i, j] < 0}
            remaining.difference_update(adjacent)
            active.extend(sorted(adjacent))
        yield (
            [points[i] for i in active],
            fmpz_mat([[g[i, j] for j in active] for i in active]),
        )


def audit_half_fibers(minimum):
    h = (minimum + 1) // 2
    fibers = defaultdict(list)
    for _, word in integer_ball(N, h):
        fibers[eval_native(word) % P].append(word)
    assert fibers[0] == [ZERO]
    largest_dimension = 0
    singular_count = 0
    for label, words in fibers.items():
        if label == 0:
            continue
        for component, gram in gram_components(words):
            dimension = len(component)
            largest_dimension = max(largest_dimension, dimension)
            rank = gram.rank()
            assert dimension - 1 <= rank <= dimension
            if rank == dimension:
                continue
            assert P**2 <= dimension**2 * h ** (dimension - 1)
            relation, nullity = fmpz_mat(component).transpose().nullspace()
            assert nullity == 1
            coeffs = [int(relation[i, 0]) for i in range(dimension)]
            assert all(v > 0 for v in coeffs) or all(v < 0 for v in coeffs)
            assert sum(coeffs) % P == 0
            singular_count += 1
    # The analogous quotient-order statement can have a singular block.
    cycle = [(1, -1, 0), (0, 1, -1), (-1, 0, 1)]
    components = list(gram_components(cycle))
    assert len(components) == 1 and components[0][1].rank() == 2
    v, w = (tuple(a - b for a, b in zip(cycle[0], other)) for other in cycle[1:])
    assert energy(v) == 6 == energy(w) and sum(a * b for a, b in zip(v, w)) == 3
    assert tuple(a + b for a, b in zip(v, w)) == tuple(3 * a for a in cycle[0])
    return (
        sum(map(len, fibers.values())),
        max(map(len, fibers.values())),
        largest_dimension,
        singular_count,
    )


def audit_chart_rates():
    ctx.prec = 110

    def exact_interval(rational):
        return arb(rational.numerator) / rational.denominator

    half_cap = exact_interval(Fraction(6731, 200000))
    rate_limits = (
        (Fraction(8, 10000), Fraction(247, 250), ".0038"),
        (Fraction(119, 10000), Fraction(419, 500), ".03329"),
    )
    for dim, z, bound in rate_limits:
        rate = (
            exact_interval(dim) * exact_interval(theta_upper(z, last=80)).log()
            - half_cap * exact_interval(z).log()
        ) / arb(2).log()
        assert rate < arb(bound)


def weighted_demo():
    prime, root = 257, 2
    weights = tuple(pow(root, j, prime) for j in range(N))
    cap = min(map(energy, reduce_rows(native_basis(N, prime, root), 0.99)))
    h = (cap + 1) // 2
    assert 27 * h * h < prime <= (2 * h + 1) ** 3
    nodes = charts = occupied = 0
    result = set()
    for shared, offset in permutations(range(K), 2):
        for high, sign, side in product((0, K), (-1, 1), (0, 1)):
            shift = unit(offset + high, sign)
            a, b = (shift, ZERO) if side == 0 else (ZERO, shift)
            rows = raw_basis(shared, shared, a, b, scalar_copies=h)
            basis = native_pair_basis(rows, prime, weights)
            replies, visited = short_vectors(basis, 3 * h, False)
            nodes += visited
            charts += 1
            assert fmpz_mat(replies).rank() <= 4
            accepted = False
            for reply in replies:
                if reply[-2:] != (1, 0):
                    continue
                u, v = reply[:N], reply[N : 2 * N]
                if max(energy(u), energy(v)) > h:
                    continue
                f = tuple(x - y for x, y in zip(u, v))
                assert f != ZERO and eval_native(f, weights) % prime == 0
                if energy(f) <= cap:
                    accepted = True
                    result.add(f)
            occupied += int(accepted)
    reference = reference_ball(cap, prime, weights)
    assert cap == 5 and result == reference and len(result) == 16
    assert (charts, nodes, occupied) == (96, 3424, 32)
    print(
        f"Weighted gate, p={prime}, cap {cap}: {charts} charts, {nodes} nodes, {occupied} occupied; {len(result)} shortest words."
    )


def main():
    cap = min(map(energy, reduce_rows(native_basis(N, P, OMEGA), 0.99)))
    h = (cap + 1) // 2
    lifted_cap = 2 * h + 1
    assert P > lifted_cap**3
    nodes = 0
    chart_count = 0
    nonempty = 0
    lifted_ranks = set()
    original = set()
    for rows in split_charts():
        chart_count += 1
        basis = native_pair_basis(rows)
        found, visited = short_vectors(basis, lifted_cap, False)
        nodes += visited
        rank = fmpz_mat(found).rank()
        assert rank in (0, 2, 4)
        lifted_ranks.add(rank // M)
        accepted = False
        for w in found:
            if w[-2:] != (1, 0):
                continue
            a, b = w[:N], w[N : 2 * N]
            if energy(a) > h or energy(b) > h:
                continue
            f = tuple(x - y for x, y in zip(a, b))
            assert f != ZERO and eval_native(f) % P == 0
            if energy(f) <= cap:
                accepted = True
                original.add(f)
        nonempty += int(accepted)
    assert len(original) > 0
    minimum = min(map(energy, original))
    reference = reference_ball(minimum)
    winners = {f for f in original if energy(f) == minimum}
    assert {energy(f) for f in reference} == {minimum}
    assert winners == reference and (cap, chart_count, nodes, nonempty) == (
        11,
        384,
        3072,
        64,
    )
    assert len(reference) == 16 and lifted_ranks == {0, 1}
    fiber_checks = audit_half_fibers(minimum)
    audit_chart_rates()
    weighted_demo()
    print(
        f"Input LLL cap {cap}, joint cap {lifted_cap}, {chart_count} affine chart pairs"
    )
    print(f"{nodes} exact rank-six nodes, lifted field ranks {sorted(lifted_ranks)}")
    print(
        f"{nonempty} occupied charts; {len(winners)} of {len(reference)} minima at {minimum}"
    )
    print(
        f"Half words, largest fiber and negative component, singular blocks: {fiber_checks}"
    )


if __name__ == "__main__":
    main()
