"""Exact algebraic checks for SIEGEL_SPECTRAL_OBSTRUCTION.md. Requires SymPy."""

from sympy import I, Matrix, Rational, diag, eye, zeros


def fourier_part(d, indices):
    p = diag(*(int(j in indices) for j in range(d)))
    return (eye(d)-p).row_join(-p).col_join(p.row_join(eye(d)-p))


def shear(x):
    d = x.rows
    return eye(d).row_join(x).col_join(zeros(d).row_join(eye(d)))


def basis_change(a):
    return diag(a, a.inv().T)


def check_action():
    g = Matrix([[3, 1], [1, 2]])
    x = Matrix([[2, Rational(1, 3)], [Rational(1, 3), -1]])
    y = Rational(7, 3)
    z = x + I*y*g
    s = fourier_part(2, [0, 1])
    f = fourier_part(2, [0])
    u = basis_change(Matrix([[1, 2], [0, 1]]))
    h = shear(Matrix([[1, -2], [-2, 3]]))
    r = basis_change(Matrix([[Rational(2, 3), 1], [0, Rational(3, 2)]]))
    transforms = [eye(4), s, f, u, h, r, f*h*u, u*s*h, r*f*u*h*s, s*r*f*h*u]
    for gamma in transforms:
        assert gamma.T*s*gamma == s
        a, b, c, e = gamma[:2, :2], gamma[:2, 2:], gamma[2:, :2], gamma[2:, 2:]
        image = (a*z+b)*(c*z+e).inv()
        actual = image.applyfunc(lambda v: v.expand(complex=True).as_real_imag()[1]).inv()
        expected = y*c*g*c.T + (c*x+e)*g.inv()*(c*x+e).T/y
        assert actual == expected
    print(f"Genus 2: inverse imaginary-part identity, {len(transforms)} integral/rational transforms")


def rank_mod_two(m):
    basis = {}
    for row in m.tolist():
        assert all(x.is_Integer for x in row)
        word = sum((int(x) % 2) << j for j, x in enumerate(row))
        while word:
            bit = word.bit_length()-1
            if bit not in basis:
                basis[bit] = word
                break
            word ^= basis[bit]
    return len(basis)


def d32_plus():
    d = 32
    basis = zeros(d)
    for j in range(d):
        basis[0, j] = Rational(1, 2)
    for j in range(1, d-1):
        basis[j, j], basis[j, j+1] = 1, -1
    basis[-1, -2], basis[-1, -1] = 1, 1
    g = basis*basis.T
    assert abs(basis.det()) == 1 and g.det() == 1
    assert all(x.is_Integer for x in g) and all(g[j, j] % 2 == 0 for j in range(d))
    # Integral words are in D_32. The other coset has 32 half-integer
    # coordinates, hence squared length >= 8, attained by the first row.
    assert sum(x*x for x in basis.row(0)) == 8
    assert sum(x*x for x in basis.row(1)) == 2
    inv = g.inv()
    assert max(inv.diagonal()) >= 8
    # For y=2, y*mu = tau/y = 4 > pi. Rational change via the cubic
    # coordinates does reach the direct gate, possible here since h=1.
    gamma = basis_change(basis.inv())
    assert rank_mod_two(2*gamma) == 2
    e = gamma[d:, d:]
    assert e*inv*e.T/2 == eye(d)/2
    print("D32+: mu=2, outside D32 squared length >=8, y=2; both integral bounds 4>pi.")
    print("D32+: rational transformation of index 4 gives imaginary part 2I (quotient rank h=1).")


if __name__ == "__main__":
    check_action()
    d32_plus()
