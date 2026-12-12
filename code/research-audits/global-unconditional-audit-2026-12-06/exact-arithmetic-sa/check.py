"""Frozen signed-magnitude SA control; numerical proposals, exact certificates."""
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import json
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack
from scipy.linalg import qr
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

N = 12


def add(*terms):
    out = {}
    for scale, poly in terms:
        for mask, coeff in poly.items():
            out[mask] = out.get(mask, 0) + scale * coeff
    return {k: v for k, v in out.items() if v}


def mul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            out[ma | mb] = out.get(ma | mb, 0) + ca * cb
    return {k: v for k, v in out.items() if v}


def cylinders(depth):
    yield {0: 1}
    for size in range(1, depth + 1):
        for sites in combinations(range(N), size):
            for signs in product((0, 1), repeat=size):
                poly = {0: 1}
                for site, sign in zip(sites, signs):
                    poly = mul(poly, {1 << site: 1} if sign else {0: 1, 1 << site: -1})
                yield poly


def value(i):
    return {1 << (2*i): 1, (1 << (2*i)) | (1 << (2*i+1)): -2}


def physical_control():
    minima = []
    for w in product(range(-2, 3), repeat=4):
        x0, x1, y0, y1 = w
        e = sum(a*a for a in w)
        if 0 < e <= 4 and (y0-x0+2*x1) % 4 == 0 and (y1-2*x0-x1) % 4 == 0:
            minima.append((e, w))
    mu = min(e for e, w in minima)
    assert mu == 4
    return mu, [w for e, w in minima if e == mu]


def build(degree):
    masks = [sum(1 << i for i in sites) for k in range(degree+1)
             for sites in combinations(range(N), k)]
    index = {mask: i for i, mask in enumerate(masks)}
    eq_polys = [add((1,value(2)),(-1,value(0)),(2,value(1)),(-4,value(4))),
                add((1,value(3)),(-2,value(0)),(-1,value(1)),(-4,value(5)))]
    energy = {1 << (2*i): 1 for i in range(4)}
    ge_polys = [add((1, energy),(-1,{0:1})), add((3,{0:1}),(-1,energy))]
    equalities = [{0:1}]
    for cylinder in cylinders(degree-2):
        equalities.extend(mul(cylinder, p) for p in eq_polys)
    positive = list(cylinders(degree))
    for cylinder in cylinders(degree-1):
        positive.extend(mul(cylinder, p) for p in ge_polys)
    erows = [{index[k]: v for k,v in row.items()} for row in equalities]
    urows = [{index[k]: -v for k,v in row.items()} for row in positive]
    return masks, erows, urows


def matrix(rows, width):
    data, ri, ci = [], [], []
    for i, row in enumerate(rows):
        for j, c in row.items():
            ri.append(i); ci.append(j); data.append(c)
    return csr_matrix((data,(ri,ci)), shape=(len(rows),width), dtype=float)


def rationalize(values):
    return [Fraction(float(v)).limit_denominator(10**6) for v in values]


def dot(row, values):
    return sum((c*values[j] for j,c in row.items()), Fraction(0))


def exact_basic_solution(proposal, erows, urows, E, A):
    values = rationalize(proposal)
    valid = lambda x: (all(dot(row,x)==int(i==0) for i,row in enumerate(erows))
                       and all(dot(row,x)<=0 for row in urows))
    if valid(values):
        return values
    active = [i for i,v in enumerate(A@proposal) if abs(v)<1e-8]
    rows = erows+[urows[i] for i in active]
    raw = matrix(rows,len(proposal)).toarray()
    _, _, pivots = qr(raw.T, pivoting=True, mode='economic')
    selected = list(pivots[:len(proposal)])
    square = Matrix([[rows[i].get(j,0) for j in range(len(proposal))] for i in selected])
    rhs = Matrix([int(i==0) for i in selected])
    numerator, denominator = DomainMatrix.from_Matrix(square).solve_den(DomainMatrix.from_Matrix(rhs))
    values = [Fraction(int(v),int(denominator)) for v in numerator.to_Matrix()]
    assert valid(values)
    return values


def sparse_certificate(values):
    return {str(i): str(v) for i,v in enumerate(values) if v}


def check_degree(degree):
    started = time.perf_counter()
    masks, erows, urows = build(degree)
    width = len(masks)
    E, A = matrix(erows,width), matrix(urows,width)
    rhs = np.zeros(len(erows)); rhs[0] = 1
    result = linprog(np.zeros(width), A_ub=A, b_ub=np.zeros(len(urows)),
                     A_eq=E, b_eq=rhs, bounds=(None,None), method='highs')
    record = {'degree': degree, 'moments':width,'equalities':len(erows),
              'inequalities':len(urows),'numerical_status':int(result.status)}
    if result.success:
        values = exact_basic_solution(result.x, erows, urows, E, A)
        assert all(dot(row,values) == int(i==0) for i,row in enumerate(erows))
        assert all(dot(row,values) <= 0 for row in urows)
        record.update(status='exact_feasible_pseudomoments',
                      certificate=sparse_certificate(values), moment_masks=masks)
    elif result.status == 2:
        # Farkas: lambda>=0, A^T lambda + E^T nu=0, nu[0]=-1.
        dual_matrix = hstack([A.T,E.T],format='csr')
        last = csr_matrix(([1.0],([0],[len(urows)])),shape=(1,len(urows)+len(erows)))
        dual_matrix = vstack([dual_matrix,last],format='csr')
        dual_rhs = np.zeros(width+1); dual_rhs[-1] = -1
        dual = linprog(np.zeros(len(urows)+len(erows)), A_eq=dual_matrix,
                       b_eq=dual_rhs, bounds=[(0,None)]*len(urows)+[(None,None)]*len(erows),
                       method='highs')
        assert dual.success, dual.message
        values = rationalize(dual.x)
        support = [i for i,v in enumerate(dual.x) if abs(v)>1e-9]
        small_matrix = Matrix(dual_matrix[:,support].toarray().astype('int64').tolist())
        small_rhs = Matrix(dual_rhs.astype('int64').tolist())
        numerator, denominator = DomainMatrix.from_Matrix(small_matrix).solve_den(DomainMatrix.from_Matrix(small_rhs))
        values = [Fraction(0)]*len(dual.x)
        for i,v in zip(support,numerator.to_Matrix()):
            values[i] = Fraction(int(v),int(denominator))
        lam, nu = values[:len(urows)], values[len(urows):]
        assert all(v>=0 for v in lam) and nu[0]==-1
        total = [Fraction(0)]*width
        for multiplier,row in zip(values,urows+erows):
            if multiplier:
                for j,c in row.items(): total[j] += multiplier*c
        assert not any(total)
        record.update(status='exact_farkas_refutation',
                      certificate=sparse_certificate(values),
                      certificate_order='inequality multipliers then equality multipliers')
    else:
        record.update(status='inconclusive', message=result.message)
    record['seconds'] = time.perf_counter()-started
    return record


if __name__ == '__main__':
    mu, shell = physical_control()
    output = {'physical_minimum':mu,'signed_shell':shell,'records':[]}
    target = Path(__file__).with_name('results.json')
    for degree in (2,3,4):
        record = check_degree(degree)
        output['records'].append(record)
        print({k:v for k,v in record.items() if k not in ('certificate','moment_masks')},flush=True)
        target.write_text(json.dumps(output,indent=2)+'\n')
