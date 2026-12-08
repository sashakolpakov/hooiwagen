"""Exact mixed local contractions and the complete value lattice."""
from fractions import Fraction as F
from math import prod
import time
import sympy as sp
from flint import fmpz_mat
from dependencies import ar,ga,relative

PAIRS=[(i,j) for i in range(3) for j in range(i,3)]

def poly_eval(column,monomials,point):
    return ga.summation(ga.scale(v,F(prod(x**e for x,e in zip(point,ex))))
                        for v,ex in zip(column,monomials) if v!=ga.ZERO)

def realify(kernel):
    n=len(kernel);out=sp.zeros(2*n)
    for i in range(n):
        for j in range(n):
            a,b=kernel[i][j]
            out[i,j]=out[i+n,j+n]=sp.Rational(a)
            out[i,j+n]=sp.Rational(b);out[i+n,j]=-sp.Rational(b)
    return out

def acquire(data):
    start=time.monotonic()
    columns=[[(F(a),F(b)) for a,b in col] for col in data['columns']]
    monomials=data['monomials'];scales=list(map(F,data['multipliers']))
    h=[[tuple(map(F,v)) for v in row] for row in data['inverse_hermitian']]
    eta={}
    for a in range(3):
        for b in range(3):
            eta[a,b]=ar.add(ar.add(h[0][0],tuple(-b*x for x in h[1][0])),
                              ar.add(tuple(-a*x for x in h[0][1]),tuple(a*b*x for x in h[1][1])))
    evaluation_kernel=[]
    for a,b in PAIRS:
        row=[]
        for c,d in PAIRS:
            p=ar.add(ar.mul(eta[a,c],eta[b,d]),ar.mul(eta[a,d],eta[b,c]))
            row.append(relative.relative_norm(tuple(v/2 for v in p)))
        evaluation_kernel.append(row)
    vand=sp.Matrix([[1,a+b,a*a+b*b,a*b,a*b*(a+b),a*a*b*b] for a,b in PAIRS])
    inverse=ar.frows(vand.inv());multipliers=[scales[i]*scales[j] for i,j in PAIRS]
    kernel=[[ga.scale(ga.summation(ga.scale(evaluation_kernel[a][b],inverse[i][a]*inverse[j][b])
                            for a in range(6) for b in range(6)),multipliers[i]*multipliers[j])
             for j in range(6)] for i in range(6)]
    assert all(kernel[i][j]==ga.conj(kernel[j][i]) for i in range(6) for j in range(6))
    points=[p for total in range(5) for p in ar.compositions(total,8)]
    assert len(points)==495
    evaluations=[];rows=[]
    for point in points:
        values=[poly_eval(col,monomials,point) for col in columns]
        products=[ga.mul(values[i],values[j]) for i,j in PAIRS]
        assert all(v.denominator==1 for pair in products for v in pair)
        evaluations.append([ga.data(v) for v in products])
        rows.append([int(v[0]) for v in products]+[-int(v[1]) for v in products])
        rows.append([int(v[1]) for v in products]+[int(v[0]) for v in products])
    hn=fmpz_mat(rows).hnf()
    basis=sp.Matrix([[int(hn[i,j]) for j in range(12)] for i in range(hn.nrows())
                     if any(hn[i,j] for j in range(12))])
    assert basis.shape==(12,12)
    p=basis.inv();s=realify(kernel);full=p.T*s*p
    assert all(v.q==1 for v in sp.Matrix(rows)*p)
    t=sp.zeros(12)
    for j in range(6):t[j,j+6]=-1;t[j+6,j]=1
    action=p.inv()*t*p
    assert all(v.q==1 for v in action) and action.T*full*action==full
    return dict(pairs=PAIRS,multipliers=list(map(str,multipliers)),
        evaluation_kernel=[[ga.data(v) for v in row] for row in evaluation_kernel],
        vandermonde_inverse=[[str(v) for v in row] for row in inverse],
        kernel=[[ga.data(v) for v in row] for row in kernel],
        realified_gram=ar.rows(s),simplex_points=points,evaluations=evaluations,
        value_row_hnf=ar.rows(basis),integer_value_basis=ar.rows(p),
        full_gram=ar.rows(full),i_action=ar.rows(action),seconds=time.monotonic()-start,
        counts=dict(simplex_points=495,quadratic_evaluations=1485,product_evaluations=2970,
                    local_permanents=36,relative_field_norms=36,hnf_rows=990,hnf_columns=12))
