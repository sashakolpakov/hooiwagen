"""Verify Gram elementary divisors and trellis widths. Requires SymPy."""

from itertools import permutations
from math import lcm, prod

from sympy import Matrix, Rational, ZZ, eye
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def clear(b):
    den = lcm(*(int(x.q) for x in b))
    return den, (den*b).applyfunc(int)


def valuation(x, p):
    def count(a):
        result = 0
        while a % p == 0:
            result += 1
            a //= p
        return result
    assert x != 0
    return count(abs(x.p)) - count(x.q)


def gram_exponents(basis, p):
    den, gram = clear(basis.T*basis)
    diagonal = smith_normal_form(gram, domain=ZZ).diagonal()
    return tuple(valuation(x/den, p) for x in diagonal)


def cut_orders(basis, order):
    n = len(order)
    _, matrix = clear(basis.extract(order, range(n)))
    left = hermite_normal_form(matrix).diagonal()
    right = hermite_normal_form(matrix[::-1, :]).diagonal()[::-1]
    index = abs(matrix.det())
    result = []
    for cut in range(n+1):
        volume = prod(left[i] if i < cut else right[i] for i in range(n))
        value, remainder = divmod(int(volume), int(index))
        assert remainder == 0
        result.append(value)
    return result


def run_case(n, p, w, direction):
    assert pow(w, n, p) == p-1 and n >= 4
    basis = eye(n)
    basis[0, 0] = p
    for i in range(1, n):
        basis[0, i] = -pow(w, i, p)
    native = cut_orders(basis, range(n))
    assert native == [1] + [p]*(n-1) + [1]
    exponents = gram_exponents(basis, p)
    assert exponents == (0,)*(n-2) + (1, 1)
    v = Matrix(direction)
    reflection = eye(n) - 2*v*v.T/v.dot(v)
    transformed = p*reflection*basis
    assert gram_exponents(transformed, p) == tuple(a+2 for a in exponents)
    orders = list(permutations(range(n))) if n == 4 else [range(n), range(n-1, -1, -1)]
    cuts = [cut_orders(transformed, o) for o in orders]
    assert all(any(c % p == 0 for c in row) for row in cuts)
    print(f"n={n} p={p} | Gram exponents={exponents} | native peak={max(native)}"
          f" | transformed peaks={min(map(max, cuts))}..{max(map(max, cuts))}")


def unequal_axis_example():
    shift = Matrix([[0,0,0,-1], [1,0,0,0], [0,1,0,0], [0,0,1,0]])
    basis = 2*eye(4) - shift
    v0, v1, v2, v3 = [basis[:,j] for j in range(4)]
    a1, a2 = v0+v2, v0-v2
    b1, b2 = v1+Rational(2,5)*a1, v3-Rational(2,5)*a2
    axes = Matrix.hstack(b1,a1,a2,b2)
    gram = axes.T*axes
    assert gram.is_diagonal()
    assert tuple(gram.diagonal()) == (Rational(17,5),10,10,Rational(17,5))
    widths = cut_orders(axes.inv()*basis, range(4))
    assert widths == [1,5,2,5,1]
    print(f"p=17 unequal rational weights={tuple(gram.diagonal())} | cuts={widths}")


if __name__ == "__main__":
    run_case(4, 17, 2, (4, 1, 0, 0))
    run_case(4, 41, 3, (5, 4, 0, 0))
    run_case(8, 17, 3, (2, 2, 2, 2, 1, 0, 0, 0))
    unequal_axis_example()
