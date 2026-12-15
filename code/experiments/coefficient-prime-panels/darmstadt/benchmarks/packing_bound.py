"""Check a finite spherical-code packing bound on the official rank-256 ideal."""
import argparse
from fractions import Fraction
import math
from pathlib import Path
import sys

from flint import arb, ctx, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cofactors import original_prime


def harmonic_dimension(j, n):
    return math.comb(n+j-1, j) - (math.comb(n+j-3, j-2) if j >= 2 else 0)


def code_bound(n=256, k=15, s=Fraction(1192617,3125000)):
    # t P_j = a_j P_{j+1} + b_j P_{j-1} for P_j(1)=1.
    assert 0 < s <= Fraction(1,2)
    a = [Fraction(n+j-2, n+2*j-2) for j in range(k+1)]
    b = [Fraction(j, n+2*j-2) for j in range(k+1)]
    dims = [harmonic_dimension(j,n) for j in range(k+1)]
    # Set the first k+1 coefficients of h=(t-s)g equal to dims.
    diag = [-s] * (k+1)
    rhs = list(map(Fraction, dims))
    for j in range(1,k+1):
        mult = a[j-1]/diag[j-1]
        diag[j] -= mult*b[j]
        rhs[j] -= mult*rhs[j-1]
    g = [Fraction(0)] * (k+1)
    g[k] = rhs[k]/diag[k]
    for j in range(k-1,-1,-1):
        g[j] = (rhs[j]-b[j+1]*g[j+1])/diag[j]
    h = [Fraction(0)] * (k+2)
    for j, c in enumerate(g):
        h[j] -= s*c
        h[j+1] += a[j]*c
        if j:
            h[j-1] += b[j]*c
    assert min(g) > 0 and h[:-1] == dims and h[-1] > 0
    mean = sum(g[j]*h[j]/dims[j] for j in range(k+1))
    assert mean == sum(g) > 0
    bound = math.floor((1-s)*sum(g)**2/mean)
    return s, bound


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 192
    index, _ = original_prime(args.instance)
    s, bound = code_bound()
    assert bound == 14520436246816290359246515
    cosine = arb(fmpq(s.numerator,s.denominator))
    upper = 2*(1-cosine) * arb(math.factorial(128)*bound*index).root(128)/arb.pi()
    assert upper.floor().unique_fmpz() == 31360003
    assert 29**128 * index < 31360003**128 < 30**128 * index
    print("Spherical code bound:", bound)
    print("Upper bound on the squared minimum:", upper)
    print("Integer upper endpoint:", 31360003)


if __name__ == "__main__":
    main()
