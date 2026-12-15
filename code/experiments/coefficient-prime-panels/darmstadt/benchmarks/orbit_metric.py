"""Certify the coefficient-norm loss when applying the quantum SIVP theorem in a rotation-invariant metric."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq, fmpz_mat, fmpz_poly

HERE=Path(__file__).resolve().parent


def block_bound(m, n):
    d=max(1,(m&-m)//2)
    order=m//d
    small=fmpz_poly.cyclotomic(order)
    k=small.degree()
    x=fmpz_poly([0,1])
    assert k*d == n and small(x**d) == fmpz_poly.cyclotomic(m)
    # In the decomposition by positions modulo d, the actual averaged metric
    # has d identical k-dimensional blocks. Powers of X act by permuting
    # the blocks and, upon wrapping around, applying this companion action.
    v=fmpz_poly([1]); vectors=[]
    for j in range(order):
        vectors.append(v)
        v=(x*v)%small
    assert v==1
    trace=Fraction(sum(int(a)**2 for v in vectors for a in v.coeffs()),order)
    phi=(arb(n).sqrt()+7)**2/(2*arb.pi())
    upper=arb(fmpq(trace.numerator,trace.denominator))
    record=dict(conductor=m,rank=n,dyadic_ring_degree=d,native_rank=k,mean_diagonal=str(trace))
    if not phi**2*upper<n*n:
        # Cyclic autocorrelations of the columns of the orbit vectors give
        # the exact integral Toeplitz numerator of the averaged block.
        correlations=[0]*k
        for j in range(k):
            coefficients=[v[j] for v in vectors]
            autocorrelation=fmpz_poly(coefficients)*fmpz_poly(coefficients[::-1])
            correlations[0]+=int(autocorrelation[order-1])
            for h in range(1,k):
                correlations[h]+=int(autocorrelation[order-1+h])+int(autocorrelation[h-1])
        assert Fraction(correlations[0],order)==trace
        gram=fmpz_mat([[correlations[abs(i-j)] for j in range(k)] for i in range(k)])
        det=int(gram.det())
        assert 0<det<=correlations[0]**k
        upper=arb(fmpq(det,order**k)).root(k)
        record["averaged_block_determinant"]=str(Fraction(det,order**k))
    ratio=phi**2*upper/n**2
    assert ratio<1 or ratio>1
    record.update(qualifies_for_squared_approx_threshold=bool(ratio<1),
                  grade_factor_upper_millionths=int((ratio*1000000).ceil().unique_fmpz()))
    return record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--conductors",type=Path,default=HERE/"rank-scaling-conductors.json")
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    ctx.prec=256
    rows=[block_bound(r["conductor"],r["rank"]) for r in json.loads(args.conductors.read_text())]
    print(json.dumps(rows,indent=2))


if __name__ == "__main__":
    main()
