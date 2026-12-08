"""Independent exact verification of the reported degree-four certificate.

Alexander Kolpakov

This does not rerun the witness search or read its implementation.
"""
import json
import sympy as s


def matrix_rows(a):
    return [[int(x) for x in row] for row in a.tolist()]


def vector(a):
    return [int(x) for x in a]


def main():
    n = 4
    J = s.Matrix([[0, 0, 0, -1], [1, 0, 0, 0],
                  [0, 1, 0, 0], [0, 0, 1, 0]])
    S = J + J.T
    U = 3*s.eye(n) + 2*S
    G = 17*s.eye(n) + 12*S
    assert S*S == 2*s.eye(n)
    assert U*U == G and U.det() == 1
    assert U.inv() == 3*s.eye(n)-2*S
    assert J.T*G*J == G and J**n == -s.eye(n)
    # An integral unimodular isometry to the ordinary cube proves the exact
    # minimum and the complete first shell without any source-ball search.
    minima = [sign*U.inv()[:, i] for i in range(n) for sign in (-1, 1)]

    T = 16
    M = s.Matrix([[65, 1, 0, 0, 0], [-46, 46, 1, 0, 0],
                  [0, -65, 5, 1, 0], [46, 46, -3, 3, 1]])
    chol = G.inv().cholesky()
    for i in range(n):
        for j in range(i+1):
            entry = T*chol[i, j]
            # Exact truncation toward zero; square comparisons avoid numerical
            # decisions about the algebraic Cholesky entries.
            a = abs(int(M[i, j]))
            assert s.sign(entry) == s.sign(M[i, j])
            assert a*a <= entry*entry < (a+1)*(a+1)
        assert M[i, i+1] == 1
        assert all(M[i, j] == 0 for j in range(i+2, n+1))
    v = s.Matrix([1, -65, 3036, -19405, 70267])
    assert M*v == s.zeros(n, 1) and M[:, 1:].det() == 1
    assert all(abs(v[i+1]) >= 2*abs(v[i]) for i in range(n))
    pinv = M.T*(M*M.T).inv()
    row_bound = max((pinv*G.inv()*pinv.T).diagonal())
    assert row_bound == s.Rational(114037529477791871,
                                  28336743947510570896)
    assert row_bound < s.Rational(1, 64)

    wall = s.Rational(579, 38810)
    eps = s.Rational(1, 8*max(abs(x) for x in v)**2)
    left, right = wall-eps, wall+eps
    walls = []
    for i, speed in enumerate(v):
        speed = abs(speed)
        lo = s.floor(left*speed-s.Rational(1, 2))+1
        hi = s.ceiling(right*speed-s.Rational(1, 2))-1
        for k in range(int(lo), int(hi)+1):
            walls.append((i, (s.Rational(k)+s.Rational(1, 2))/speed))
    assert walls == [(3, wall)]

    def decode(t):
        assert all(not (t*x-s.Rational(1, 2)).is_Integer for x in v)
        return M*s.Matrix([s.floor(t*x+s.Rational(1, 2)) for x in v])

    states = [decode(wall-eps/2), decode(wall+eps/2)]
    assert states == [s.Matrix([-1, -1, 1, 0]),
                      s.Matrix([-1, -1, 0, -3])]
    energies = [int((y.T*G*y)[0]) for y in states]
    assert energies == [51, 139]
    g = states[1]-states[0]
    C = s.Matrix.hstack(*[J**i*g for i in range(n)])
    index = abs(C.det())
    det_gram = (C.T*G*C).det()
    assert index == 82 and det_gram == 6724
    # Fourth powers of squared normalized determinants give an exact rational
    # check of nd_min(C Z^4)^2 > gamma^2 B for unary invariant lattices.
    assert det_gram > s.Rational(9, 4)**n
    w = s.Matrix([-3, 2, 0, -2])
    coeff = s.Matrix([0, 1, -1, 0])
    assert states[1] == w+C*coeff and w in minima
    coset_minima = [z for z in minima
                    if all(x.is_Integer for x in C.inv()*(z-states[1]))]
    assert w in coset_minima and w not in states

    print(json.dumps({
        "verified": True, "source_minimum": 1,
        "source_first_shell_size": len(minima),
        "T": T, "max_squared_rounding_row_norm": str(row_bound),
        "interval": [str(left), str(right)],
        "strict_states": [vector(y) for y in states],
        "strict_energies": energies, "marked_index": int(index),
        "marked_gram_determinant": int(det_gram),
        "minimum": vector(w), "coset_coefficients": vector(coeff),
        "all_source_minima_in_coset": [vector(z) for z in coset_minima],
        "M": matrix_rows(M), "G": matrix_rows(G), "J": matrix_rows(J)
    }, indent=2))


if __name__ == "__main__":
    main()
