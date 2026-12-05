"""Recover a degree-32 native line from two rotated sums of input LLL rows."""

from itertools import combinations_with_replacement
from math import lcm

import numpy as np
from flint import fmpq_poly, fmpz, fmpz_mat
from folded_anchor_windows import native_basis, reduce_rows
from native_cube_midpoint_pivot import rotate
from native_parametric_direction_lift import short_vectors

N, P, OMEGA = 32, 79228162514264337593544297601, 10036722331269305444635444603
M, K = 8, 4
SCAN_PRIME = 1000033
X = fmpq_poly([0, 1])
F_POLY = X**M + 1
K_POLY = X**N + 1


def energy(word):
    return sum(x * x for x in word)


def scalar_inverse(x, modulus):
    gcd, inverse, _ = x.xgcd(modulus)
    assert gcd == 1
    return inverse


def canonical(word, step):
    return min(tuple(rotate(word, j)) for j in range(0, 2 * N, step))


def donor_bank():
    basis = reduce_rows(native_basis(N, P, OMEGA), 0.99)
    cap = min(map(energy, basis))
    donor_cap = 17 * cap // 8
    bank = {}
    raw = 0
    for i, j in combinations_with_replacement(range(N), 2):
        for shift in range(2 * N):
            word = tuple(a + b for a, b in zip(basis[i], rotate(basis[j], shift)))
            if 0 < energy(word) <= donor_cap:
                bank.setdefault(canonical(word, K), (word, (i, j, shift)))
                raw += 1
    for i, word in enumerate(basis):
        word = tuple(word)
        if energy(word) <= donor_cap:
            bank.setdefault(canonical(word, K), (word, (i, -1, 0)))
            raw += 1
    return cap, donor_cap, raw, list(bank.values())


def projection_root():
    assert fmpz(SCAN_PRIME).is_prime() and (SCAN_PRIME - 1) % (2 * M) == 0
    for a in range(2, SCAN_PRIME):
        root = pow(a, (SCAN_PRIME - 1) // (2 * M), SCAN_PRIME)
        if pow(root, M, SCAN_PRIME) == SCAN_PRIME - 1:
            return root
    raise AssertionError("expected a splitting prime")


def plane_image(words, r, root):
    shifted = np.array([rotate(x, r) for x in words], dtype=np.int64).reshape(-1, M, K)
    words = np.array(words, dtype=np.int64).reshape(-1, M, K)
    powers = np.array([pow(root, j, SCAN_PRIME) for j in range(M)])
    left = (words * powers[None, :, None]).sum(axis=1) % SCAN_PRIME
    right = (shifted * powers[None, :, None]).sum(axis=1) % SCAN_PRIME
    return np.stack(
        [
            (left[:, i] * right[:, j] - left[:, j] * right[:, i]) % SCAN_PRIME
            for i in range(K)
            for j in range(i + 1, K)
        ],
        axis=1,
    )


def incident_pairs(images):
    # For coordinate pairs 01,02,03,12,13,23, the wedge pairs complementary
    # Plücker coordinates with signs +,-,+,+,-,+.
    dual = images[:, ::-1] * np.array([1, -1, 1, 1, -1, 1])
    for start in range(0, len(images), 64):
        end = min(start + 64, len(images))
        products = images[start:end] @ dual[start:].T
        matches = np.argwhere(products % SCAN_PRIME == 0)
        yield from ((start + int(i), start + int(j)) for i, j in matches if j > i)


def as_field_columns(word):
    return [fmpq_poly([word[i + K * j] for j in range(M)]) for i in range(K)]


def one_field_kernel(columns):
    rows = [list(col) for col in zip(*columns)]
    pivots = []
    for col in range(K):
        row = len(pivots)
        pivot = next((i for i in range(row, K) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[row], rows[pivot] = rows[pivot], rows[row]
        multiplier = scalar_inverse(rows[row][col], F_POLY)
        rows[row] = [v * multiplier % F_POLY for v in rows[row]]
        for i, values in enumerate(rows):
            if i == row or not values[col]:
                continue
            rows[i] = [
                (b - values[col] * a) % F_POLY for a, b in zip(rows[row], values)
            ]
        pivots.append(col)
    if len(pivots) != K - 1:
        return None
    free = next(i for i in range(K) if i not in pivots)
    vector = [fmpq_poly([0]) for _ in range(K)]
    vector[free] = fmpq_poly([1])
    for i, col in enumerate(pivots):
        vector[col] = -rows[i][free]
    return vector


def native_line_basis(element):
    cols = [(element * X ** (K * i)) % K_POLY for i in range(M)]
    generators = []
    for col in cols:
        den = lcm(*(int(col[i].denominator) for i in range(N)))
        generators.append([int(col[i] * den) for i in range(N)])
    null, rank = fmpz_mat(generators).nullspace()
    assert rank == N - M
    constraints = [
        [int(null[i, j]) for j in range(rank)] + [pow(OMEGA, i, P)] for i in range(N)
    ]
    normal, hnf_transforms = fmpz_mat([*constraints, [0] * rank + [-P]]).hnf(
        transform=True
    )
    vectors = [
        row[:-1]
        for row, image in zip(hnf_transforms.tolist(), normal.tolist())
        if not any(image)
    ]
    assert len(vectors) == M
    return [list(map(int, row)) for row in fmpz_mat(vectors).lll().tolist()]


def key_for_line(element):
    parts = as_field_columns(element)
    pivot = next(c for c in parts if c)
    inverse = scalar_inverse(pivot, F_POLY)
    return tuple(str(c * inverse % F_POLY) for c in parts)


def solve():
    cap, donor_cap, raw, bank = donor_bank()
    words = [word for word, _ in bank]
    root = projection_root()
    print(
        f"LLL cap {cap}, donor cap {donor_cap}; {raw} raw donors, {len(bank)} after rotation within F"
    )
    best = cap
    witnesses = []
    first = [as_field_columns(word) for word in words]
    second = [as_field_columns(rotate(word, 1)) for word in words]
    rotation = 1
    tested = actual = nodes = fibers = 0
    priced = set()
    for i, j in incident_pairs(plane_image(words, rotation, root)):
        tested += 1
        solution = one_field_kernel([first[i], second[i], first[j], second[j]])
        if solution is None:
            continue
        actual += 1
        # g_i(a+bX)+g_j(c+dX)=0; the candidate line is generated by g_j/(a+bX).
        a, b, *_ = solution
        denominator = sum(
            (a[d] * X ** (K * d) + b[d] * X ** (K * d + 1) for d in range(M)),
            fmpq_poly(),
        )
        element = (
            fmpq_poly(list(words[j])) * scalar_inverse(denominator, K_POLY)
        ) % K_POLY
        key = key_for_line(element)
        if key in priced:
            continue
        priced.add(key)
        fibers += 1
        short, visited = short_vectors(native_line_basis(element), cap, False)
        nodes += visited
        for word in short:
            q = energy(word)
            assert (
                0 < q <= cap
                and not sum(coeff * pow(OMEGA, i, P) for i, coeff in enumerate(word))
                % P
            )
            if q >= best:
                continue
            best = q
            witness = (bank[i][1], bank[j][1], energy(words[i]), energy(words[j]), word)
            witnesses.append(witness)
            print(f"improvement {best}, witness {witness}", flush=True)
    counts = (cap, donor_cap, raw, len(bank), tested, actual, fibers, nodes)
    print(
        f"Counted LLL and donor caps, raw/deduplicated donors, modular and exact "
        f"incidences, distinct lines, and SVP nodes {counts}",
        flush=True,
    )
    return best, witnesses, counts


if __name__ == "__main__":
    best, witnesses, counts = solve()
    assert best == 190
    assert counts == (199, 422, 6693, 6628, 1748, 1648, 391, 5319)
    assert witnesses[0][:4] == ((2, 24, 55), (16, 23, 55), 358, 414)
