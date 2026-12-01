"""Fixed exact Gram-LLL for the finite kernel proposal.

Delta=3/4; size reduce in descending column order; round half upwards;
swap adjacent columns on a strict Lovasz violation. All computations
are rational/integer and the final basis/GS identities are replayed.
"""
from fractions import Fraction as F

from exact_svp import ldl
from scalar_schur import congruence, identity
from sunit_probe import determinant


def nearest_integer(x):
    y = x+F(1, 2)
    return y.numerator//y.denominator


def lll_basis(g):
    n = len(g)
    mu, d = ldl(g)
    basis = [list(row) for row in identity(n)]
    k = 1
    while k < n:
        for j in reversed(range(k)):
            q = nearest_integer(mu[k][j])
            if q:
                for i in range(n):
                    basis[i][k] -= q*basis[i][j]
                for i in range(j):
                    mu[k][i] -= q*mu[j][i]
                mu[k][j] -= q
        if d[k] >= (F(3, 4)-mu[k][k-1]**2)*d[k-1]:
            k += 1
            continue
        alpha, oldprev, oldcur = mu[k][k-1], d[k-1], d[k]
        newprev = oldcur+alpha*alpha*oldprev
        beta = alpha*oldprev/newprev
        for row in basis:
            row[k-1], row[k] = row[k], row[k-1]
        for j in range(k-1):
            mu[k-1][j], mu[k][j] = mu[k][j], mu[k-1][j]
        for i in range(k+1, n):
            p, q = mu[i][k-1], mu[i][k]
            mu[i][k] = p-alpha*q
            mu[i][k-1] = q+beta*(p-alpha*q)
        mu[k][k-1] = beta
        d[k-1], d[k] = newprev, oldprev*oldcur/newprev
        k = max(k-1, 1)
    result = tuple(map(tuple, basis))
    assert abs(determinant(result)) == 1
    actual_mu, actual_d = ldl(congruence(g, result))
    assert actual_mu == mu and actual_d == d
    assert all(abs(mu[i][j]) <= F(1, 2) for i in range(n) for j in range(i))
    assert all(d[i] >= (F(3, 4)-mu[i][i-1]**2)*d[i-1] for i in range(1, n))
    return result
