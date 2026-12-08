"""Alexander Kolpakov. Exact local copy with explicit delta and accounting.

Source: experiments/deterministic_gram_lll.py. The reduction order, half-up
rounding and exact update formulas are unchanged. No reference data are read.
"""
from fractions import Fraction as F
import time

from exact_svp import ldl
from scalar_schur import congruence, identity
from sunit_probe import determinant


def nearest_integer(x):
    y = x + F(1, 2)
    return y.numerator // y.denominator


def lll_basis(g, delta, report):
    n = len(g)
    stats = {"iterations": 0, "swaps": 0, "size_reductions": 0}
    start = time.monotonic()
    report("initial_exact_ldl", stats)
    mu, d = ldl(g)
    stats["initial_ldl_seconds"] = time.monotonic() - start
    basis = [list(row) for row in identity(n)]
    k = 1
    reduction_start = time.monotonic()
    while k < n:
        stats["iterations"] += 1
        for j in reversed(range(k)):
            q = nearest_integer(mu[k][j])
            if q:
                stats["size_reductions"] += 1
                for i in range(n):
                    basis[i][k] -= q * basis[i][j]
                for i in range(j):
                    mu[k][i] -= q * mu[j][i]
                mu[k][j] -= q
        if d[k] >= (delta - mu[k][k-1] ** 2) * d[k-1]:
            k += 1
        else:
            alpha, oldprev, oldcur = mu[k][k-1], d[k-1], d[k]
            newprev = oldcur + alpha * alpha * oldprev
            beta = alpha * oldprev / newprev
            for row in basis:
                row[k-1], row[k] = row[k], row[k-1]
            for j in range(k-1):
                mu[k-1][j], mu[k][j] = mu[k][j], mu[k-1][j]
            for i in range(k+1, n):
                p, q = mu[i][k-1], mu[i][k]
                mu[i][k] = p - alpha * q
                mu[i][k-1] = q + beta * (p - alpha * q)
            mu[k][k-1] = beta
            d[k-1], d[k] = newprev, oldprev * oldcur / newprev
            k = max(k-1, 1)
            stats["swaps"] += 1
        if stats["iterations"] % 25 == 0:
            report("exact_lll_reduction", {**stats, "current_k": k})
    stats["reduction_seconds"] = time.monotonic() - reduction_start
    result = tuple(map(tuple, basis))
    report("exact_final_basis_checks", stats)
    check_start = time.monotonic()
    basis_determinant = determinant(result)
    assert abs(basis_determinant) == 1
    reduced_gram = congruence(g, result)
    actual_mu, actual_d = ldl(reduced_gram)
    assert actual_mu == mu and actual_d == d
    assert all(abs(mu[i][j]) <= F(1, 2) for i in range(n) for j in range(i))
    assert all(d[i] >= (delta - mu[i][i-1] ** 2) * d[i-1] for i in range(1, n))
    stats["final_basis_check_seconds"] = time.monotonic() - check_start
    stats["basis_determinant"] = basis_determinant
    return result, reduced_gram, stats
