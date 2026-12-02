"""Exact Cayley intersection replay for systematic module congruences.

For A=[-H,I], s=2Q, T=[[0,-A*],[A,0]], let U=(I+sT)(I-sT)^-1,
D=det(I-sT) in ordinary INTEGER coefficient coordinates, and C=2sQ.
The replay verifies on the entire lattice, through an integral difference
of congruence maps, that
  (R^d + C R^k) intersect U*[(1/D)R^d + (C/D)R^k]
  = ker(A mod Q) + C R^k.
The plus signs above denote the displayed direct sums. Each chart has a
diagonal coefficient Gram. The identity is not an efficiency theorem for
optimizing their intersection. Only standard-library exact arithmetic.
"""
from fractions import Fraction as F
import json
import time

from row_comparison_search import integer_ball, inverse, mm, mv, row_matrix
from sunit_probe import determinant


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def add(a, b, factor=1):
    return [[x + factor * y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def scaled(a, scalar):
    return [[scalar * x for x in row] for row in a]


def integral(a):
    return all(F(x).denominator == 1 for row in a for x in row)


def energy(x):
    return sum(z * z for z in x)


def action(n, r):
    d = n * r
    return [[(-1 if j % n == n - 1 else 1)
             if i == j // n * n + (j + 1) % n else 0 for j in range(d)] for i in range(d)]


def max_bits(*matrices):
    return max(max(abs(F(x).numerator).bit_length(), F(x).denominator.bit_length())
               for a in matrices for row in a for x in row)


def replay_case(n, modulus, h):
    k, ell = len(h), len(h[0])
    if n < 1 or n & (n - 1) or modulus < 1:
        raise ValueError("dyadic degree and positive integer modulus required")
    if any(len(row) != ell or any(len(x) != n or any(type(z) is not int for z in x)
                                   for x in row) for row in h):
        raise ValueError("H must be a rectangular integral R_n matrix")
    one, zero = (1,) + (0,) * (n - 1), (0,) * n
    field_rows = [tuple(tuple(-z for z in x) for x in row)
                  + tuple(one if i == j else zero for j in range(k)) for i, row in enumerate(h)]
    a = [row for field_row in field_rows for row in row_matrix(field_row, n)]
    d, kn, total = (ell + k) * n, k * n, (ell + 2 * k) * n
    jt = action(n, ell + 2 * k)
    assert mm(a, action(n, ell + k)) == mm(action(n, k), a)
    t = [[0] * total for _ in range(total)]
    for i, row in enumerate(a):
        for j, coefficient in enumerate(row):
            t[d + i][j] = coefficient
            t[j][d + i] = -coefficient
    assert transpose(t) == scaled(t, -1) and mm(t, jt) == mm(jt, t)
    s, c = 2 * modulus, 4 * modulus * modulus
    minus = add(ident(total), t, -s)
    plus = add(ident(total), t, s)
    denominator = determinant(minus)
    assert denominator > 0 and denominator % (2 * modulus) == 1
    u = mm(plus, inverse(minus))
    assert mm(transpose(u), u) == ident(total) and mm(u, jt) == mm(jt, u)
    reflection = [row if i < d else [-x for x in row] for i, row in enumerate(u)]
    assert transpose(reflection) == reflection
    assert mm(reflection, reflection) == ident(total)
    du = scaled(u, denominator)
    assert integral(du)
    b = add(ident(kn), mm(a, transpose(a)), s * s)
    assert determinant(b) == denominator
    adj = scaled(inverse(b), denominator)
    assert integral(adj) and mm(b, adj) == scaled(ident(kn), denominator)
    assert all((int(adj[i][j]) - int(i == j)) % modulus == 0
               for i in range(kn) for j in range(kn))
    assert [row[:d] for row in du[d:]] == scaled(mm(adj, a), 2 * s)
    diag = [1] * d + [c] * kn
    b1 = [[diag[i] * int(i == j) for j in range(total)] for i in range(total)]
    b1inv = [[F(int(i == j), diag[i]) for j in range(total)] for i in range(total)]
    b2 = scaled(mm(transpose(u), b1), F(1, denominator))
    reflected_basis = scaled(mm(reflection, b1), F(1, denominator))
    assert reflected_basis == [
        [x if j < d else -x for j, x in enumerate(row)] for row in b2
    ]
    b2inv = scaled(mm(b1inv, u), denominator)
    assert mm(b2inv, b2) == ident(total)
    assert mm(transpose(b2), b2) == scaled(mm(transpose(b1), b1), F(1, denominator ** 2))
    f = mm(b2inv, b1)
    # This is a certificate for ALL coefficient vectors, not a point test:
    # B1*z lies in E2 iff F*z is integral iff A*x/Q is integral.
    native = [[F(a[i - d][j], modulus) if i >= d and j < d else F(0)
               for j in range(total)] for i in range(total)]
    integer_difference = add(f, native, -1)
    assert integral(integer_difference)
    assert mm(f, jt) == mm(jt, f)
    assert c * c > modulus * modulus
    # Q times an original coordinate is a nonzero kernel word, of energy Q^2.
    # Every nonzero auxiliary coordinate in E1 costs >=C^2>Q^2. Hence this
    # original-coordinate ball is the ENTIRE potentially winning E1 ball.
    original_min = intersection_min = None
    original_witness = intersection_witness = None
    checked = 0
    for x in integer_ball(d, modulus * modulus):
        if not any(x):
            continue
        checked += 1
        congruent = all(z % modulus == 0 for z in mv(a, x))
        augmented = x + (0,) * kn
        inside_second = all(z.denominator == 1 for z in mv(b2inv, augmented))
        assert inside_second == congruent
        value = energy(x)
        if congruent and (original_min is None or value < original_min):
            original_min, original_witness = value, x
        if inside_second and (intersection_min is None or value < intersection_min):
            intersection_min, intersection_witness = value, augmented
    assert original_min == intersection_min and original_min is not None
    assert not any(intersection_witness[d:])
    answer = {"degree": n, "modulus": modulus, "input_ring_rank": ell + k,
              "auxiliary_ring_rank": k, "ordinary_dimension": total,
              "s": s, "C": c, "D": denominator,
              "D_mod_2Q": denominator % (2 * modulus),
              "whole_lattice_congruence_certificate": True,
              "unitary_and_root_action_verified": True,
              "both_chart_grams_diagonal": True,
              "exact_original_and_intersection_minimum": original_min,
              "original_witness": original_witness,
              "winning_auxiliary_coordinates_zero": True,
              "complete_original_ball_nonzero_points": checked,
              "largest_matrix_entry_bits": max_bits(u, b1, b2, f, integer_difference)}
    if n == 1 and modulus == 2 and k == ell == 1:
        numerator = [[int(x) for x in row] for row in du]
        assert numerator == [[1, 32, 8], [32, 1, -8], [-8, 8, -31]]
        answer["two_hand_U_numerator"] = numerator
        answer["two_hand_U_denominator"] = denominator
    return answer


def replay():
    started = time.monotonic()
    cases = [replay_case(1, 2, [[(1,)]]),
             replay_case(1, 3, [[(1,)]]),
             replay_case(2, 3, [[(2, 1)]]),
             replay_case(4, 2, [[(1, 1, 0, 0)]]),
             replay_case(1, 2, [[(1,), (1,)], [(0,), (1,)]])]
    assert [x["exact_original_and_intersection_minimum"] for x in cases] == [2, 2, 3, 3, 2]
    return {"status": "PASS", "cases": cases,
            "runtime_seconds": round(time.monotonic() - started, 3),
            "scope": "Exact full-lattice reduction and finite SVP replays; no general intersection optimizer."}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
