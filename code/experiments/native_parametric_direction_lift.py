"""Read a full-rank quartic-field profile through one native modular equation.

The eight rows describe a reciprocal family constructed on the known degree-32
energy-190 fixture. Its scalar parameter is not supplied to the decoder. The
small instance uses exact lattice enumeration, not the general filtration oracle.
"""

from fractions import Fraction
from itertools import combinations
from math import isqrt, lcm

from flint import fmpq_poly, fmpz_mat, fmpz_mod_poly_ctx

N, M, K = 32, 4, 8
P = 79228162514264337593544297601
OMEGA = 10036722331269305444635444603
THETA = pow(OMEGA, K, P)
BUDGET = 199
POLES = (0, 1, 2, 3, 4, 5, 6, 10)
ROWS = (
    (0, 8, 9, 5),
    (0, 3, 3, -5),
    (-1, 0, 0, -1),
    (1, 2, -7, 5),
    (-3, 0, -15, -4),
    (-18, -12, 4, -8),
    (-4, -4, -9, 7),
    (0, -18, 11, -1),
)
Y = fmpq_poly([0, 1])
MODULUS = Y**M + 1
NUMERATORS = tuple(fmpq_poly(list(row)) for row in ROWS)


def evaluate(row, base):
    return sum(value * pow(base, i, P) for i, value in enumerate(row)) % P


def poly_quotient(a, b):
    g, inverse, _ = b.xgcd(MODULUS)
    assert g == 1
    return (a * inverse) % MODULUS


def height_cap():
    sizes = [sum(map(abs, row)) for row in ROWS]
    # On edge (i,j), f_i/f_j=a_i(T-c_j)/(a_j(T-c_i)).
    # The squared operator norm of its two numerator/denominator rows is
    # bounded by the sum of the four squared coefficient l1 norms.
    return min(
        (
            BUDGET
            * (
                (1 + POLES[i] ** 2) * sizes[j] ** 2
                + (1 + POLES[j] ** 2) * sizes[i] ** 2
            ),
            i,
            j,
        )
        for i, j in combinations(range(K), 2)
    )


def residue_candidates(parts, weights, degree, proper_groups=()):
    """Return None if the tested rows do not constrain a projective residue."""
    assert any(parts) and len(parts) == len(weights)

    def weighted(indices):
        return sum((weights[i] * parts[i] for i in indices), parts[0] * 0)

    native = weighted(range(len(parts)))
    if native:
        polynomial = native
        infinity = native.degree() < degree
    elif any(
        0 < len(group) < len(parts) and not weighted(group) for group in proper_groups
    ):
        polynomial = parts[0]
        for part in parts[1:]:
            polynomial = polynomial.gcd(part)
        infinity = all(part.degree() < degree for part in parts)
    else:
        return None
    roots = sorted(int(r) for r, _ in polynomial.roots())
    return roots + ([None] if infinity else [])


def singular_controls():
    ctx = fmpz_mod_poly_ctx(17)
    t = ctx.gen()
    weights = [pow(3, j, 17) for j in range(4)]
    parts = [t, -6 * t, ctx.one(), ctx([-6])]
    assert residue_candidates(parts, weights, 1, [(0, 1)]) == []
    assert residue_candidates([(t - 2) * a for a in parts], weights, 2, [(0, 1)]) == [2]
    assert residue_candidates([t, -6 * t + 1], weights[:2], 1) == [None]
    assert residue_candidates([t, -6 * t], weights[:2], 1) is None


def projective_roots():
    field = fmpz_mod_poly_ctx(P)
    t = field.gen()
    parts = []
    for i, row in enumerate(ROWS):
        member = field([evaluate(row, THETA)])
        for j in range(K):
            if i != j:
                member *= t - POLES[j]
        parts.append(member)
    # Lagrange evaluation at the distinct poles proves rank eight over Fp
    # and hence over the original quartic number field.
    assert all(
        part(POLES[i]) and all(not part(POLES[j]) for j in range(K) if j != i)
        for i, part in enumerate(parts)
    )
    roots = residue_candidates(parts, [pow(OMEGA, i, P) for i in range(K)], K - 1)
    assert roots is not None
    return roots


def projective_lattice(r):
    coefficients = [pow(THETA, i, P) for i in range(M)]
    reading = (
        [0] * M + coefficients
        if r is None
        else coefficients + [-r * c % P for c in coefficients]
    )
    # Express the one congruence using an integral slack and project its HNF kernel.
    check = fmpz_mat([[c] for c in [*reading, -P]])
    normal, transform = check.hnf(transform=True)
    rows = [
        row[:-1]
        for row, reduced in zip(transform.tolist(), normal.tolist())
        if not any(reduced)
    ]
    basis = fmpz_mat(rows).lll()
    assert abs(basis.det()) == P
    return [list(map(int, row)) for row in basis.tolist()]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def grams(basis):
    orthogonal = []
    lengths = []
    coefficients = []
    for b in basis:
        row = [Fraction(v) for v in b]
        factors = []
        for old, sq in zip(orthogonal, lengths):
            scale = dot(old, b) / sq
            factors.append(scale)
            row = [v - scale * u for v, u in zip(row, old)]
        orthogonal.append(row)
        lengths.append(dot(row, row))
        coefficients.append(factors)
    return coefficients, lengths


def short_vectors(basis, cap, stop_first):
    factors, lengths = grams(basis)
    z = [0] * len(basis)
    found = []
    nodes = 0

    def search(j, remaining):
        nonlocal nodes
        nodes += 1
        if j < 0:
            if any(z):
                found.append(
                    tuple(
                        sum(a * row[i] for a, row in zip(z, basis))
                        for i in range(len(basis[0]))
                    )
                )
            return
        offset = sum((factors[i][j] * z[i] for i in range(j + 1, len(z))), Fraction(0))
        radius = isqrt(int(remaining / lengths[j])) + 1
        mid = (-offset).__floor__()
        candidates = sorted(
            range(mid - radius, mid + radius + 2), key=lambda a: abs(a + offset)
        )
        for a in candidates:
            price = lengths[j] * (a + offset) ** 2
            if price <= remaining:
                z[j] = a
                search(j - 1, remaining - price)
                if stop_first and found:
                    return
        z[j] = 0

    search(len(z) - 1, Fraction(cap))
    return found, nodes


def saturated_native_line(profile):
    generators = []
    for shift in range(M):
        columns = [((Y**shift) * w) % MODULUS for w in profile]
        values = [poly[j] for j in range(M) for poly in columns]
        common = lcm(*(int(v.denominator) for v in values))
        generators.append([int(v * common) for v in values])
    null, dimension = fmpz_mat(generators).nullspace()
    assert dimension == N - M
    constraints = [
        [int(null[i, j]) for j in range(dimension)] + [pow(OMEGA, i, P)]
        for i in range(N)
    ]
    constraints.append([0] * dimension + [-P])
    normal, transform = fmpz_mat(constraints).hnf(transform=True)
    basis = [
        row[:-1]
        for row, image in zip(transform.tolist(), normal.tolist())
        if not any(image)
    ]
    assert len(basis) == M
    return [list(map(int, row)) for row in fmpz_mat(basis).lll().tolist()]


def decode():
    cap, first, second = height_cap()
    assert pow(OMEGA, N, P) == P - 1 and pow(THETA, M, P) == P - 1 and cap**M < P
    roots = projective_roots()
    decoded = []
    all_words = set()
    for r in roots:
        hits, visited = short_vectors(projective_lattice(r), cap, True)
        if not hits:
            decoded.append((r, visited, "empty"))
            continue
        u, v = fmpq_poly(list(hits[0][:M])), fmpq_poly(list(hits[0][M:]))
        # The norm determinant bound ensures any other affordable pair is on this line.
        if v:
            t = poly_quotient(u, v)
            equal_poles = [j for j in range(K) if t == POLES[j]]
            if equal_poles:
                profile = [
                    NUMERATORS[j] if j in equal_poles else fmpq_poly([])
                    for j in range(K)
                ]
            else:
                profile = [
                    poly_quotient(a, t - POLES[j]) for j, a in enumerate(NUMERATORS)
                ]
        else:
            t = None
            profile = list(NUMERATORS)
        words, child_nodes = short_vectors(
            saturated_native_line(profile), BUDGET, False
        )
        assert all(
            0 < dot(word, word) <= BUDGET and not evaluate(word, OMEGA)
            for word in words
        )
        all_words.update(words)
        decoded.append((r, visited, str(t), child_nodes, len(words)))
    return cap, (first, second), roots, decoded, all_words


def main():
    singular_controls()
    cap, edge, roots, decoded, words = decode()
    print(
        f"n={N}, lower-field degree {M}, profile rank {K}; edge {edge}, squared cap {cap}"
    )
    print(f"Native roots {roots}; exact reconstruction and native-line nodes {decoded}")
    print(
        f"Returned {len(words)} physical words, energies {sorted({dot(w, w) for w in words})}"
    )
    assert cap == 121987 and edge == (1, 2)
    assert len(roots) == 2 and decoded[0][1:] == (9, "empty")
    assert decoded[1][1:] == (10, str(1 + Y), 25, 8)
    assert len(words) == 8 and {dot(w, w) for w in words} == {190}
    assert pow(OMEGA, K, P) + 1 in roots
    assert any(str(1 + Y) in row for row in decoded)


if __name__ == "__main__":
    main()
