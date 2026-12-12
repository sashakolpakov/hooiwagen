"""Exact terminal-window and joint-congruence checks."""
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, isqrt

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form


def check_terminal_intervals():
    n = 8
    m = factorial(2 * n)
    norm_bound = 1 + n * m
    scale_unit = 2 * m
    requested_cores = 1024
    lower = requested_cores * 100 * n * norm_bound**2
    s = scale_unit * ((lower + m * scale_unit - 1) // (m * scale_unit))
    cores = m * s // (100 * n * norm_bound**2)
    eye = sp.eye(n)
    shift = eye[:, 1:].row_join(-eye[:, 0])
    W = eye + m * sum((shift**i for i in range(1, n)), sp.zeros(n))
    F = s * eye + W
    Q = int(F.det())
    adj = F.adjugate()
    assert Q == ((s + 1 + m)**n + (s + 1 - m)**n) // 2
    assert gcd(Q, 2*m) == 1 and s >= 200 * norm_bound
    assert all(gcd(int(a), Q) == 1 for a in adj[:, 0])
    powers = [W**i for i in range(n)]
    right = sp.Matrix.hstack(*(w[:, 0] for w in powers))
    assert gcd(int(right.det()), Q) == 1
    for i in range(n):
        left = sp.Matrix.vstack(*(w[i, :] for w in powers))
        assert gcd(int(left.det()), Q) == 1

    source_axis_cost = Fraction(sum(int(x)**2 for x in adj[:, 0]), Q**2)
    assert all(sum(int(x)**2 for x in adj[:, j]) == source_axis_cost * Q**2
               for j in range(n))
    assert Fraction(2, (s + norm_bound)**2) > Fraction(1, (s - norm_bound)**2)
    assert source_axis_cost <= Fraction(1, (s - norm_bound)**2)
    for j in range(1, n):
        sign = 1 if W[0, j] > 0 else -1
        numerator = -sign * int(adj[0, j])
        assert all(2 * cores * abs(int(x)) < Q for x in adj[:, j])
        for ell in range(1, cores + 1):
            assert (4*ell - 1)*m*Q < 4*s**2*ell*numerator < (4*ell + 1)*m*Q

    worst_window = 0
    windows = 0
    for size in range(1, n-1):
        for T in combinations(range(n), size):
            # Centering is exact above. The same word works for the whole window.
            local = min(sum(int(adj[i, j])**2 for i in T)
                        for j in range(1, n) if j not in T)
            worst_window = max(worst_window, local)
            windows += 1
    # Multiply by total trace n; ell^2 increases with ell.
    trace_bound = Fraction(n * worst_window * cores**2, Q**2)
    assert trace_bound * 100 < source_axis_cost

    # Find the first core excluded by a single source-integrality reading
    # all the way to the final core. The only candidate integer is 0.
    row_sq = sum(int(x)**2 for x in W[0, :])
    assert Fraction((4*cores+1)*m, 4*s) < Fraction(1, 4)
    assert 16 * row_sq < (s-norm_bound)**2
    start = next(ell for ell in range(1, cores+1)
                 if Fraction((4*ell-1)*m, 4*s)**2 >
                 Fraction(row_sq, (s-norm_bound)**2))
    print(f"Accepted cube pencil: n={n}, s={s}, Q_bits={Q.bit_length()}.")
    print(f"{cores} disjoint terminal cores, {windows} nonempty window choices each.")
    print("Exact trace-budget upper bounds through every core are below mu/100.")
    print(f"One integer reading excludes cores {start} through {cores} at the upper cap.")


def check_joint_progression(radix):
    n = 4
    Q = radix**n + 1
    u = sp.Matrix([radix**i for i in range(n)])
    # First row is deliberately chosen so that the kernel has a nontrivial stride.
    A = sp.Matrix([[1, (Q-1)//radix, 0, 0]])
    e = sp.eye(n)[:1, :]
    generators = sp.eye(n).row_join(u/Q)
    image = (Q*e).col_join(A) * generators
    assert all(x.is_integer for x in image)
    H = hermite_normal_form(sp.Matrix(image.rows, image.cols, [int(x) for x in image]))
    d = int(H[0, 0])
    assert d > 1 and H[1, 0] == 0
    inverse = (A*A.T).inv()
    radius_factor = ((e - e*A.T*inverse*A) * e.T)[0]
    b = (u.dot(u))/Q**2
    width = isqrt(int(sp.floor(b*(A*A.T)[0])))
    visits = []
    for a in range(-width, width + 1):
        lower_coefficient = sp.Rational(a, H[1, 1])
        if lower_coefficient.q != 1:
            continue
        residue = int(H[0, 1] * lower_coefficient) % d
        center = Q * (e*A.T*inverse)[0] * a
        radius_sq = Q**2 * (b - a**2*inverse[0]) * radius_factor
        if radius_sq < 0:
            continue
        left = max(-(Q//2), int(sp.ceiling(center-sp.sqrt(radius_sq))))
        right = min(Q//2, int(sp.floor(center+sp.sqrt(radius_sq))))
        first = left + (residue-left) % d
        visits.extend(t for t in range(first, right+1, d) if t != 0)

    def cost(t):
        centered = [(int(x)*t + Q//2) % Q - Q//2 for x in u]
        return sum(x*x for x in centered)
    ref = {t for t in range(-(Q//2), Q//2+1) if t and cost(t) <= b*Q**2}
    assert ref <= set(visits)
    assert min(map(cost, visits)) == min(map(cost, ref))
    print(f"Q={Q}, stride={d}, {len(visits)} nonzero label visits, "
          f"{len(ref)} capped labels, optimum numerator={min(map(cost, ref))}.")


if __name__ == "__main__":
    check_terminal_intervals()
    for radix in (2, 4):
        check_joint_progression(radix)
