"""Recover A2 shells from exact normalized moment coefficients, with a sheared basis.

Run: python3 experiments/centered_dual_shell_moments.py  (requires SymPy).
The oracle models ideal Hermite/Poisson moment data on the dual sampler by
exact power series on the primal lattice. No Gaussian sampling is performed.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt

import sympy as sp


CAP = 6


def convolve(a, b):
    return tuple(sum(a[k] * b[j-k] for k in range(j+1)) for j in range(CAP+1))


def exponents(dim, degree):
    if dim == 1:
        yield (degree,)
        return
    for k in range(degree+1):
        for tail in exponents(dim-1, degree-k):
            yield (k,) + tail


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def normalized_oracle(shear):
    """Generate numerator data in the native parity decomposition, then divide by theta."""
    dim = shear.rows
    base = sp.Matrix([[2, -1], [-1, 2]])
    if dim == 3:
        base = sp.diag(base, 1)
    assert shear.det() in (1, -1)
    physical = shear.T * base * shear
    coordinates = defaultdict(list)
    # On A2 with x=(u,v), 2q(x)=(2u-v)^2+3v^2. Enumerate in these
    # parity-coupled orthogonal coordinates, apart from the optional Z axis.
    for w in range(-isqrt(2*CAP), isqrt(2*CAP)+1):
        for v in range(-isqrt(2*CAP//3), isqrt(2*CAP//3)+1):
            if (w-v) % 2:
                continue
            for z in (range(-isqrt(CAP), isqrt(CAP)+1) if dim == 3 else [0]):
                grade = (w*w + 3*v*v)//2 + z*z
                if grade > CAP:
                    continue
                x = [(w+v)//2, v] + ([z] if dim == 3 else [])
                # All measurements are pairings against the *written* basis.
                pairings = shear.T * base * sp.Matrix(x)
                coordinates[grade].append(tuple(map(int, pairings)))
    unit = (1,) + (0,)*CAP
    one_minus_theta = (0,) + tuple(-len(coordinates[j]) for j in range(1, CAP+1))
    inverse = list(unit)
    term = unit
    for _ in range(CAP):
        term = convolve(term, one_minus_theta)
        inverse = [a+b for a, b in zip(inverse, term)]

    @lru_cache(maxsize=None)
    def normalized(alpha):
        if sum(alpha) % 2:
            return (0,) * (CAP+1)
        numerator = tuple(sum(sp.prod(v**e for v, e in zip(y, alpha))
                              for y in coordinates[j]) for j in range(CAP+1))
        return convolve(numerator, inverse)

    return physical, normalized


def recover_raw(gram, normalized):
    """The second contraction is t*theta'/theta. Reconstruct theta with constant 1."""
    d = gram.rows
    axes = [tuple(int(i == j) for i in range(d)) for j in range(d)]
    dual = gram.inv()
    log_derivative = [sum(dual[i, j] * normalized(add(axes[i], axes[j]))[k]
                          for i in range(d) for j in range(d)) for k in range(CAP+1)]
    assert log_derivative[0] == 0
    theta = [sp.Integer(1)]
    for j in range(1, CAP+1):
        value = sum(log_derivative[k]*theta[j-k] for k in range(1, j+1))/j
        assert value.is_Integer and value >= 0
        theta.append(value)

    @lru_cache(maxsize=None)
    def raw(alpha):
        return convolve(theta, normalized(alpha))

    assert raw((0,)*d) == tuple(theta)
    return theta, raw


def recover_support(gram, raw, grade, size):
    """Construct a full-rank monomial evaluation basis from the moments alone."""
    d = gram.rows
    if not size:
        return set(), 0
    basis = []
    inverse = sp.zeros(0)
    # On one integral shell through grade q, the integral self-pairing
    # separates a point by an indicator polynomial of degree at most 2q.
    for degree in range(2*grade+1):
        for alpha in exponents(d, degree):
            column = sp.Matrix(len(basis), 1, [raw(add(a, alpha))[grade] for a in basis])
            coeff = inverse*column
            residual = raw(add(alpha, alpha))[grade] - (column.T*coeff)[0, 0]
            assert residual >= 0
            if not residual:
                continue
            top = inverse + coeff*coeff.T/residual
            inverse = top.row_join(-coeff/residual).col_join(
                (-coeff.T/residual).row_join(sp.Matrix([[1/residual]])))
            basis.append(alpha)
            if len(basis) == size:
                break
        if len(basis) == size:
            break
    assert len(basis) == size
    coord = []
    for i in range(d):
        unit = tuple(int(k == i) for k in range(d))
        shifted = sp.Matrix(size, size,
                            lambda a, b: raw(add(unit, add(basis[a], basis[b])))[grade])
        coord.append(inverse * shifted)
    assert all(a*b == b*a for a in coord for b in coord)

    # The balanced integer address is injective on the Cauchy bounds for
    # all individual pairings. Its simple rational eigenvalues encode the
    # joint eigenvalues of the commuting multiplication matrices.
    bound = max(isqrt(int(grade*gram[i, i])) for i in range(d))
    radix = max(3, 2*bound+1)
    address = sum((radix**i * op for i, op in enumerate(coord)), sp.zeros(size))
    eigenvalues = address.charpoly().as_poly().ground_roots()
    assert len(eigenvalues) == size and all(multiplicity == 1 for multiplicity in eigenvalues.values())
    recovered = set()
    dual = gram.inv()
    for value in eigenvalues:
        assert value.is_Integer
        remaining = int(value)
        y = []
        for _ in range(d):
            digit = (remaining+bound) % radix - bound
            assert abs(digit) <= bound
            y.append(digit)
            remaining = (remaining-digit)//radix
        assert remaining == 0
        # The evaluation row is verified against *every* coordinate operator.
        row = sp.Matrix([[sp.prod(z**e for z, e in zip(y, a)) for a in basis]])
        assert all(row*op == y[i]*row for i, op in enumerate(coord))
        x = dual * sp.Matrix(y)
        assert all(v.is_Integer for v in x) and (x.T*gram*x)[0] == grade
        recovered.add(tuple(map(int, x)))
    assert len(recovered) == size
    return recovered, max(sum(a) for a in basis)


def direct_written_enumeration(gram):
    """Separate exhaustive comparator. Uses only the sheared ordinary Gram."""
    d = gram.rows
    dual = gram.inv()
    bounds = [isqrt(int(sp.floor(CAP*dual[i, i]))) for i in range(d)]
    out = [set() for _ in range(CAP+1)]
    entries = [[int(gram[i, j]) for j in range(d)] for i in range(d)]
    for x in product(*(range(-b, b+1) for b in bounds)):
        q = sum(x[i]*entries[i][j]*x[j] for i in range(d) for j in range(d))
        if q <= CAP:
            out[q].add(x)
    return out


def run(name, shear):
    gram, normalized = normalized_oracle(shear)
    theta, raw = recover_raw(gram, normalized)
    truth = direct_written_enumeration(gram)
    # In all fixtures normalizing introduces a nonzero second coefficient at
    # a physically empty grade. This makes omitting the trace recurrence fail.
    assert any(not theta[k] and normalized(alpha)[k] and not raw(alpha)[k]
               for alpha in exponents(gram.rows, 2) for k in range(1, CAP+1))
    degrees = []
    for grade, count in enumerate(theta):
        recovered, degree = recover_support(gram, raw, grade, int(count))
        assert recovered == truth[grade], (name, grade)
        degrees.append(degree)
    print(f'{name:16s} grade 0..{CAP} counts {list(map(int, theta))}, '
          f'maximum basis degree {max(degrees)}, joint coordinates verified')


if __name__ == '__main__':
    run('A2', sp.eye(2))
    run('sheared A2', sp.Matrix([[1, 5], [0, 1]]))
    run('sheared A2 + Z', sp.Matrix([[1, 3, 2], [0, 1, -2], [0, 0, 1]]))
