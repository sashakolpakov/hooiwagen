"""Exact degree-two replay of the fixed physical parity construction.

Run with python3 check_global_theta_parity.py. Requires SymPy. All printed
tests are integer or rational. No discrete Gaussian probabilities are sampled.
"""

from itertools import product
from math import isqrt

from sympy import Matrix, Rational, eye, integer_nthroot


def root_interval(value, degree, bits=80):
    """Enclose a positive rational radical between consecutive dyadics."""
    q = Rational(value)
    numerator = (int(q.p) << (degree * bits)) // int(q.q)
    lo = int(integer_nthroot(numerator, degree)[0])
    return Rational(lo, 1 << bits), Rational(lo + 1, 1 << bits)


def representative(interval):
    lo, hi = interval
    return (lo + hi) / 2


def four_shears(i, j, t, inv_t):
    # U(t-1)L(1)U(1/t-1)L(-t) gives diag(t,1/t) on axes i,j.
    return ((True, i, j, t - 1), (False, j, i, 1),
            (True, i, j, inv_t - 1), (False, j, i, -t))


def compiled_matrix(a, b, bits):
    # C^-1 A = L_31(-1) diag(a,b,1/(ab)).
    factors = [(True, 0, 2, 0), (False, 2, 0, -1)]
    factors += four_shears(0, 2, a, 1/a)
    factors += four_shears(1, 2, b, 1/b)
    step = 1 << bits
    result = eye(3)
    for pos, (upper, row, col, value) in enumerate(factors):
        assert upper == (pos % 2 == 0)
        block = step * eye(3)
        for i, j in product(range(3), repeat=2):
            if not (i < j if upper else i > j):
                continue
            parity = int(abs(i-j) == 1)
            target = value if (i, j) == (row, col) else 0
            # Closest integer of the given parity, choosing the upper one at a tie.
            entry = 2 * int((step*target - parity + 1) // 2) + parity
            block[i, j] = entry
        result *= block
    c = eye(3)
    c[2, 0] = c[2, 1] = 1
    return c * result, step ** len(factors)


def rational_certificates(m, t, s, ai, bi, sigma2, eps):
    norm = [[(0, 0) for _ in range(3)] for _ in range(3)]
    norm[0][0], norm[1][1], norm[2][1] = ai, bi, bi
    norm[2][2] = tuple(4*b for b in bi)
    squared_error = sum(max(abs(m[i,j]/t-l), abs(m[i,j]/t-u))**2
                        for i in range(3) for j in range(3)
                        for l,u in (norm[i][j],))
    inverse_bound = 1/ai[0]**2 + Rational(9, 8)/bi[0]**2
    if squared_error * inverse_bound >= eps**2:
        return False
    source = Matrix([[s,0,0], [0,4,8], [0,8,32]])
    gram = m.T*m
    lo, hi = sigma2
    lower = gram - (1-eps)**2 * t**2 * hi * source
    upper = (1+eps)**2 * t**2 * lo * source - gram
    return (t**2 * lo >= 4*6 + 16 and
            all(mat[:j,:j].det() > 0 for mat in (lower, upper) for j in (1,2,3)))


def graph_row(m, modulus):
    pivot = m[:2,:2]
    det = int(pivot.det())
    assert det % 2 == 1
    row = m[2,:2] * pivot.adjugate() * pow(det, -1, modulus)
    h = tuple(int(x) % modulus for x in row)
    assert all(x % 2 == 1 for x in h)
    assert all((m[2,j]-h[0]*m[0,j]-h[1]*m[1,j]) % modulus == 0
               for j in range(3))
    return h


def full_minimum(m):
    """Exact SVP of the physical lattice, independent of the source grades."""
    gram = m.T*m
    cap = min(gram[i,i] for i in range(m.cols))
    inverse = gram.inv()
    limits = [isqrt(int(cap*inverse[i,i])) for i in range(m.cols)]
    words = []
    for v in product(*(range(-b,b+1) for b in limits)):
        if not any(v):
            continue
        physical = m*Matrix(v)
        price = physical.dot(physical)
        if price <= cap:
            words.append((price, v, tuple(physical)))
    value = min(w[0] for w in words)
    return value, [w for w in words if w[0] == value], limits


def run(cutoff):
    s = 2*cutoff + 1
    ai = root_interval(Rational(s, 8), 3)
    bi = root_interval(Rational(1, 8*s), 6)
    sigma2 = root_interval(Rational(1, 64*s), 3)
    eps = Rational(1, 100*(s+2))
    for bits in range(8, 41):
        m, t = compiled_matrix(representative(ai), representative(bi), bits)
        if rational_certificates(m, t, s, ai, bi, sigma2, eps):
            break
    else:
        raise ArithmeticError("the precision budget did not certify the Gram")
    modulus = t**3
    assert m.det() == modulus
    assert m.applyfunc(lambda x: x % 2) == Matrix([[1,0,0],[0,1,0],[1,1,0]])
    row = graph_row(m, modulus)
    actual, site_shell, limits = full_minimum(m)
    expected_bit = int(cutoff < 2)
    expected_grade = 3 if cutoff == 1 else 4
    for _, (y, u, v), w in site_shell:
        assert s*y*y + 2*(u*u + (u+4*v)**2) == expected_grade
        assert w[0] % 2 == y % 2 == expected_bit
    # M has only constant ring coefficients, so the two coefficient sites
    # are orthogonal copies. Every shortest word occupies exactly one site.
    assert len(site_shell) == 2
    wrong_lower = (1-eps)**2 * t**2 * sigma2[0] * (expected_grade+1)
    assert wrong_lower > actual
    print(f"B={cutoff}: source grade {expected_grade}, bit={expected_bit}, "
          f"4 physical shortest words; rounding bits={bits}, "
          f"T=2^{t.bit_length()-1}, det=T^3=2^{modulus.bit_length()-1}")
    print(f"  graph row mod 2={tuple(x%2 for x in row)}, physical first lane=y mod 2; "
          f"full site search limits={limits}, minimum bits={int(actual).bit_length()}")
    print("  relative operator error, both Gram bounds and lambda>=40 certified")


if __name__ == "__main__":
    # One site of the source graph has the exact minimum two at (u,v)=(±1,0).
    original, source_min, _ = full_minimum(Matrix([[1,0],[1,4]]))
    assert original == 2 and len(source_min) == 2
    run(1)
    run(2)
