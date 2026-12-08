"""One fixed exact sparse coefficient search; no old solver imports."""
from itertools import product
from math import comb, isqrt
from pathlib import Path
import hashlib
import json
import time
import sympy as s

ROOT = Path(__file__).resolve().parent
x, y, a, b = s.symbols('x y a b')
cvars = s.symbols('c0:4', real=True)
I = s.I

def clean(z):
    return s.expand(z)

def diagonal_coefficients(p):
    return s.Poly(clean(p.subs(x, a-(1-I)*b/2).subs(y, b)), a, b)

def chart_pair(p, q, degree):
    pp = diagonal_coefficients(p)
    qq = diagonal_coefficients(q)
    return clean(sum(pp.coeff_monomial(a**j*b**(degree-j))
                     * s.conjugate(qq.coeff_monomial(a**j*b**(degree-j)))
                     / (s.Integer(2)**j * comb(degree, j))
                     for j in range(degree+1)))

def original_monomial_gram(degree, covariance):
    out = []
    for j in range(degree+1):
        row = []
        for k in range(degree+1):
            z = sum(s.Integer(comb(j,h)*comb(degree-j,k-h))
                    * covariance[0,0]**h * covariance[0,1]**(j-h)
                    * covariance[1,0]**(k-h)
                    * covariance[1,1]**(degree-j-k+h)
                    for h in range(max(0,k-(degree-j)),min(j,k)+1))
            row.append(clean(z/s.Integer(comb(degree,k))))
        out.append(row)
    return s.Matrix(out)

def original_pair(p, q, degree, gram):
    pp, qq = s.Poly(p,x,y), s.Poly(q,x,y)
    pv = s.Matrix([[pp.coeff_monomial(x**j*y**(degree-j))
                    for j in range(degree+1)]])
    qv = s.Matrix([s.conjugate(qq.coeff_monomial(x**j*y**(degree-j)))
                   for j in range(degree+1)])
    return clean((pv*gram*qv)[0])

def prod_int(values):
    result = 1
    for value in values:
        result *= value
    return result

def integer_polynomial(p):
    poly = s.Poly(clean(p), *cvars)
    assert all(z.is_Rational for z in poly.coeffs())
    denominator = int(s.ilcm(*[z.q for z in poly.coeffs()]))
    terms = [(mon, int(z*denominator)) for mon,z in poly.terms()]
    def evaluate(c):
        return sum(z*prod_int(cj**ej for cj,ej in zip(c,mon)) for mon,z in terms)
    return denominator, terms, evaluate

def main():
    start = time.perf_counter()
    H = s.Matrix([[2,1+I],[1-I,2]])
    f = clean(x*y*(x+y)*(x-I*y)*(x+(1-I)*y)*((1+I)*x+y))
    columns = [f+x**6, x**6]
    c1, c2 = cvars[0]+I*cvars[1], cvars[2]+I*cvars[3]
    records, polys = [], {}
    checked_entries = 0
    for power in (1,2):
        degree = 6*power
        products = [clean(columns[0]**j * columns[1]**(power-j))
                    for j in range(power+1)]
        weights = [comb(power,j)*c1**j*c2**(power-j) for j in range(power+1)]
        monomial_gram = original_monomial_gram(degree,H.inv().T)
        gram = s.zeros(power+1)
        for j,p in enumerate(products):
            for k,q in enumerate(products):
                value = chart_pair(p,q,degree)
                assert value == original_pair(p,q,degree,monomial_gram)
                gram[j,k] = value
                checked_entries += 1
        polys[power] = clean(sum(weights[j]*s.conjugate(weights[k])*gram[j,k]
                                for j in range(power+1) for k in range(power+1)))
    real_gram = s.hessian(polys[1],cvars)/2
    assert real_gram == real_gram.T
    assert all(real_gram[:j,:j].det()>0 for j in range(1,5))
    inverse = real_gram.inv()
    threshold = s.Rational(7,64)
    squared_bounds = [threshold*inverse[j,j] for j in range(4)]
    bounds = [isqrt(int(z.p)//int(z.q)) for z in squared_bounds]
    base_den,_,base_eval = integer_polynomial(polys[1])
    tests = {}
    for power in (1,2):
        tests[power] = integer_polynomial(polys[power]*2**(6*power))
    box_count,ellipsoid_count = 0,0
    passing = {1:[],2:[]}
    for c in product(*(range(-v,v+1) for v in bounds)):
        box_count += 1
        if not any(c) or base_eval(c)*64 >= base_den*7:
            continue
        ellipsoid_count += 1
        for power in (1,2):
            den,_,evaluate=tests[power]
            value=evaluate(c)
            assert value>=0
            if value<den:
                passing[power].append({'coefficients':list(c),'ratio':str(s.Rational(value,den))})
    for power in (1,2):
        rows=[z['coefficients'] for z in passing[power]]
        matrix=s.Matrix(rows) if rows else s.zeros(0,4)
        den,terms,_=tests[power]
        records.append({'power':power,'passing':passing[power],
                        'rational_span_rank':matrix.rank(),
                        'ratio_polynomial_denominator':den,
                        'ratio_polynomial_terms':[[list(mon),z] for mon,z in terms]})
    six_square=chart_pair(f**2,f**2,12)
    assert six_square==s.Rational(1,7392)
    assert six_square*2**12==s.Rational(128,231)
    graph=[s.Rational(4**power,comb(2*power,power))**2/s.Integer(2)**power
           for power in (1,2,3,4)]
    assert graph==[2,s.Rational(16,9),s.Rational(32,25),s.Rational(1024,1225)]
    aa,bb=s.symbols('aa bb',real=True)
    square_coefficients=s.Matrix([aa**2,2*aa*bb,bb**2])
    square_coefficients[0]=0
    projected=clean((square_coefficients.T*s.diag(1,s.Rational(1,2),1)*square_coefficients)[0])
    assert projected==2*aa**2*bb**2+bb**4
    endpoint_mean=(projected.subs({aa:2,bb:0})+projected.subs({aa:0,bb:1}))/2
    midpoint=projected.subs({aa:1,bb:s.Rational(1,2)})
    assert midpoint==s.Rational(9,16)>endpoint_mean==s.Rational(1,2)
    out={'status':'PASS','kind':'fixed_exact_coefficient_enumeration_not_general_convex_optimizer',
         'seconds':time.perf_counter()-start,'sympy_version':s.__version__,
         'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'base_norm_polynomial':str(polys[1]),'square_norm_polynomial':str(polys[2]),
         'base_real_gram':[[str(z) for z in real_gram.row(j)] for j in range(4)],
         'coordinate_squared_bounds':[str(z) for z in squared_bounds],
         'coefficient_bounds':bounds,'box_vectors_including_zero':box_count,
         'nonzero_jensen_ellipsoid_vectors':ellipsoid_count,
         'independent_product_gram_entries':checked_entries,'search':records,
         'six_factor_square_ratio':'128/231','rounded_graph_power_ratios':[str(z) for z in graph],
         'nonconvex_projected_polynomial':str(projected),
         'nonconvex_projection_midpoint':str(midpoint),'nonconvex_projection_endpoint_mean':str(endpoint_mean)}
    with (ROOT/'results.json').open('x') as file:
        json.dump(out,file,indent=2)
    print(json.dumps({'status':'PASS','seconds':out['seconds'],'search':
                     [{'power':r['power'],'count':len(r['passing']),
                       'rank':r['rational_span_rank']} for r in records]}))

if __name__=='__main__':
    main()
