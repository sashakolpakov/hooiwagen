"""Price supplied native lines at the conjugate-tuple precision and beyond.

Run python3 experiments/high_precision_affine_flat.py. A CRT lift and integer
normal forms build the full physical preimage without iterating the parameter.
An independent enumeration of the original ball checks every recovered word.
"""

from fractions import Fraction
from math import isqrt

from absolute_affine_tower import Place, multiply, norm, shell
from flint import fmpz_mat

N, PRIME, OMEGA, CAP = 8, 17, 3, 10
ZERO = (0,) * N


def word(*terms):
    out = [0] * N
    for index, value in terms:
        out[index] += value
    return tuple(out)


def evaluate(v):
    return sum(a * pow(OMEGA, i, PRIME) for i, a in enumerate(v)) % PRIME


def add_scaled(x, y, a):
    return tuple(u + a * v for u, v in zip(x, y, strict=True))


def dot(x, y):
    return sum(u * v for u, v in zip(x, y, strict=True))


def native_lift(v, place):
    # Adding an integral multiple of pi^t preserves the entire local label.
    prime_value = evaluate(place.pi_power)
    coefficient = (-evaluate(v) * pow(prime_value, -1, PRIME)) % PRIME
    lifted = add_scaled(v, place.pi_power, coefficient)
    assert evaluate(lifted) == 0 and place.label(lifted) == place.label(v)
    return lifted


def line_lattice(place, direction):
    basis = [word((0, PRIME))]
    basis.extend(word((j, 1), (0, -pow(OMEGA, j, PRIME))) for j in range(1, N))
    # Native ideal and pi are coprime, so the kernel on P equals pi^t P.
    kernel = [multiply(v, place.pi_power) for v in basis]
    assert abs(int(fmpz_mat(kernel).det())) == PRIME * place.mod**place.f
    rows = kernel + [native_lift(direction, place)]
    matrix = fmpz_mat([row for row in fmpz_mat(rows).hnf().tolist() if any(row)])
    assert any(a % 3 for a in place.label(direction))
    assert abs(int(matrix.det())) == PRIME * place.mod ** (place.f - 1)
    return [tuple(map(int, row)) for row in matrix.lll().tolist()]


def gram_schmidt(basis):
    orthogonal = []
    for row in basis:
        v = row
        for u in orthogonal:
            v = add_scaled(v, u, -Fraction(dot(row, u), dot(u, u)))
        orthogonal.append(v)
    return orthogonal


def shorten_affine_flat(offset, basis, cap):
    gs = gram_schmidt(basis)
    norms = [dot(v, v) for v in gs]
    rank = len(basis)
    while rank and norms[rank - 1] > 4 * cap:
        rank -= 1
    assert rank <= 2, "the supplied fixture is meant to leave at most two dimensions"
    spent = Fraction(0)
    stages = 0
    for i in range(len(basis) - 1, rank - 1, -1):
        target = -Fraction(dot(offset, gs[i]), norms[i])
        nearest = round(target)
        stages += 1
        spent += (nearest - target) ** 2 * norms[i]
        if spent > cap:
            return set(), rank, stages, 0
        offset = add_scaled(offset, basis[i], nearest)
    points = set()
    nodes = 0

    def visit(i, representative, remaining):
        nonlocal nodes
        nodes += 1
        if i < 0:
            assert norm(representative) <= cap
            points.add(representative)
            return
        target = -Fraction(dot(representative, gs[i]), norms[i])
        d, a = target.denominator, target.numerator
        radius = isqrt(int(remaining * d * d / norms[i]))
        lo, hi = -((radius - a) // d), (a + radius) // d
        for s in range(lo, hi + 1):
            cost = (s - target) ** 2 * norms[i]
            visit(i - 1, add_scaled(representative, basis[i], s), remaining - cost)

    visit(rank - 1, offset, cap - spent)
    return points, rank, stages, nodes


def audit_line(x, origin, step, place):
    y = place.label(x)
    # An invertible projection recovers the only possible parameter directly.
    pivot = next(i for i, v in enumerate(step) if v % 3)
    s = ((y[pivot] - origin[pivot]) * pow(step[pivot], -1, place.mod)) % place.mod
    if all(
        (a - b - s * c) % place.mod == 0
        for a, b, c in zip(y, origin, step, strict=True)
    ):
        return s
    return None


def main():
    assert pow(OMEGA, N, PRIME) == PRIME - 1
    # Three explicitly supplied flats. The first origin is nonnative, the
    # second has a known native base point and the third tests rejection.
    gaussian = word((4, 1))
    root_relation = word((1, 1), (0, -OMEGA))
    flats = [
        ("1+X+sX^4", word((0, 1), (1, 1)), gaussian),
        ("1+X+X^4+s(X-3)", word((0, 1), (1, 1), (4, 1)), root_relation),
        ("1+s(X-3)", word((0, 1)), root_relation),
    ]
    calculated = []
    # The conjugate-tuple bound for one direction in the ambient ring.
    tuple_precision = 1
    while 3 ** ((N // 2) * tuple_precision) <= (9 * 2 * CAP) ** N:
        tuple_precision += 1
    for t in (tuple_precision, 80, 128):
        place = Place(N, t)
        basis_cache = {}
        for name, origin, direction in flats:
            if direction not in basis_cache:
                basis_cache[direction] = line_lattice(place, direction)
            basis = basis_cache[direction]
            hit, rank, stages, trials = shorten_affine_flat(
                native_lift(origin, place), basis, CAP
            )
            value, step = place.label(origin), place.label(direction)
            assert all(
                evaluate(x) == 0 and audit_line(x, value, step, place) is not None
                for x in hit
            )
            calculated.append((place, name, value, step, hit))
            energies = sorted(norm(x) for x in hit)
            print(
                f"t={t} parameter bits={place.mod.bit_length()} flat={name}"
                f" remaining rank={rank} GS rows visited={stages}"
                f" residual enumeration nodes={trials} energies={energies}"
            )
    size = 0
    native_words = []
    for energy in range(CAP + 1):
        layer = shell(N, energy)
        size += len(layer)
        native_words.extend(x for x in layer if evaluate(x) == 0)
    for place, name, origin, step, hit in calculated:
        reference = {
            x for x in native_words if audit_line(x, origin, step, place) is not None
        }
        assert reference == hit, (place.t, name)
    assert min(map(norm, (x for x in native_words if x != ZERO))) == 3
    print(
        f"original oracle: {size} physical words through {CAP}, {len(native_words)} native"
        f" including zero, {len(calculated) * len(native_words)} flat memberships checked"
    )


if __name__ == "__main__":
    main()
