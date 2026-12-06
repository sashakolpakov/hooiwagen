"""Finite rank-two test of a rounded objective and one-feature corrections."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, lcm
from functools import reduce

from filtered_row_shell import exact_shell, form
from row_comparison_search import row_matrix


def rotate(x):
    """Simultaneous negacyclic shift in each four-dimensional track."""
    return (-x[3], *x[:3], -x[7], *x[4:7])


def profile(x):
    rotations = [tuple(x)]
    for _ in range(3):
        rotations.append(rotate(rotations[-1]))
    return tuple(sum(z[i] * z[j] for z in rotations)
                 for i, j in combinations_with_replacement(range(8), 2))


def evaluate(weights, x):
    return sum(a * b for a, b in zip(weights, profile(x)))


def gram(weights):
    # Input weights price 2*sum weights_ij u_ij, hence the polar Gram is integral.
    units = [tuple(int(i == j) for j in range(8)) for i in range(8)]
    diagonal = [evaluate(weights, x) for x in units]
    return [[evaluate(weights, tuple(a + b for a, b in zip(x, y))) - diagonal[i] - diagonal[j]
             for j, y in enumerate(units)] for i, x in enumerate(units)]


def main():
    n, d, k = 4, 8, 1
    F = (d + 7) ** 2
    p = d * (d + 1) // 2
    W = n * (F * d) ** 2
    U = 2 * W
    C0 = 1 + p * U * (1 + 2 * k * U) ** k
    # eta=1/4. Round up to a multiple of four for an exact coarse tie.
    E0 = (1 + 2 * k * U) ** k
    amplification = 1 + 2 * U * (p + k * C0)
    C = 32 * F**2 * W * (p + k * C0 + amplification * (k + 1) * E0)
    M = 1 << 2048
    B = M + 1
    zero, one, minus_u = (0, 0, 0, 0), (1, 0, 0, 0), (-1, -1, 0, 0)
    rows = [row_matrix((one, zero), n), row_matrix((minus_u, one), n)]
    G = form(rows, [M + 1, M])
    assert reduce(gcd, (x for row in G for x in row)) == 1
    # Exact dual coordinate readers are the columns of G^-1, giving z(x)=x.
    target_weights = [Fraction(C * G[i][j] * (1 if i == j else 2), B * n)
                      for i, j in combinations_with_replacement(range(d), 2)]
    rounded = [round(x) for x in target_weights]
    cluster = exact_shell(G, 5 * M // 4)
    values = sorted(set(cluster.values()))
    assert values == [M, M + 1]
    profiles = {profile(x) for x in cluster}
    assert len(cluster) == 16 and len(profiles) == 2
    def shell(sign):
        w = rounded.copy()
        w[0] += sign
        current = gram(w)
        cap = min(2 * evaluate(w, x) for x in cluster)
        result = exact_shell(current, cap)
        assert result and len(set(result.values())) == 1
        assert all(x in cluster for x in result)
        return result
    low, coarse, high = shell(-1), shell(0), shell(1)
    assert set(coarse) == set(cluster)
    assert {cluster[x] for x in low} == {M + 1}
    assert {cluster[x] for x in high} == {M}
    oracle_calls = 0

    def oracle(weights):
        nonlocal oracle_calls
        denominator = lcm(*(Fraction(v).denominator for v in weights))
        integral = [int(denominator * v) for v in weights]
        matrix = gram(integral)
        cap = min(2 * evaluate(integral, x) for x in cluster)
        answer = exact_shell(matrix, cap)
        best = min(answer.values())
        choices = [x for x, value in answer.items() if value == best]
        assert all(x in cluster for x in choices)
        oracle_calls += 1
        # At a coarse tie, choose the vector with worse original energy.
        return max(choices, key=cluster.__getitem__)

    x0 = oracle(rounded)
    assert cluster[x0] == M + 1
    u0 = profile(x0)
    new_profile = None
    for j in range(p):
        for sign in (-1, 1):
            w = rounded.copy()
            w[j] += sign * amplification
            word = oracle(w)
            if profile(word) != u0:
                new_profile = profile(word)
                break
        if new_profile is not None:
            break
    assert new_profile is not None
    delta = tuple(v - w for v, w in zip(new_profile, u0))
    pivot = next(i for i, x in enumerate(delta) if x)
    residual = sum(v * (a - b) for v, a, b in zip(delta, target_weights, rounded))
    c_star = residual / delta[pivot]
    # For this fixture |c_star|<1/(2U+1), so all integer sign tests
    # z+c_star*v, |v|<=2U, are preserved by the following rational.
    assert 0 < abs(c_star) < Fraction(1, 2 * U + 1)
    base = rounded.copy()
    base[pivot] += Fraction(1 if c_star > 0 else -1, 2 * U + 1)
    xw = oracle(base)
    assert cluster[xw] == M
    for j in range(p):
        if j == pivot:
            continue
        for sign in (-1, 1):
            w = base.copy()
            w[j] += sign * amplification * delta[pivot]
            w[pivot] -= sign * amplification * delta[j]
            assert cluster[oracle(w)] == M
    print(f"Adaptive scan: one observed rank increase, {oracle_calls} exact LDL queries, "
          "then a certified stop.")
    print(f"Primitive Gram; minimum has {M.bit_length()} bits. "
          f"Cluster energies M and M+1 have multiplicities 8 and 8.")
    print(f"Two profiles, affine dimension one; C has {C.bit_length()} bits.")
    print(f"Exact coarse ties: {len(coarse)}. Correction +1 selects {len(high)} true minima; "
          f"correction -1 selects {len(low)} vectors at M+1.")


if __name__ == "__main__":
    main()
