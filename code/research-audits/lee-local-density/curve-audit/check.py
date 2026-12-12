"""Alexander Kolpakov. Fixed exact quadratic-residue control."""
from itertools import product
from functools import reduce
import json

P, F, N = 11, 4, 8
ZERO = (0, 0, 0, 0)
BASIS = tuple(tuple(int(i == j) for j in range(F)) for i in range(F))
ONE, W = BASIS[:2]


def add(a, b):
    return tuple((x+y) % P for x, y in zip(a, b))


def scale(a, x):
    return tuple(v*x % P for v in a)


def mul(a, b):
    c = [0]*7
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    for k in range(6, 3, -1):
        c[k-4] += c[k]
        c[k-2] -= 3*c[k]
    return tuple(v % P for v in c[:F])


def power(a, n):
    result = ONE
    while n:
        if n & 1:
            result = mul(result, a)
        a = mul(a, a)
        n //= 2
    return result


def trace(a):
    out = reduce(add, (power(a, P**j) for j in range(F)), ZERO)
    assert out[1:] == (0, 0, 0)
    return out[0]


def inverse(matrix):
    work = [r[:] + list(BASIS[i]) for i, r in enumerate(matrix)]
    for i in range(F):
        j = next(k for k in range(i, F) if work[k][i])
        work[i], work[j] = work[j], work[i]
        work[i] = list(scale(work[i], pow(work[i][i], -1, P)))
        for j in range(F):
            if i != j:
                mult = work[j][i]
                work[j] = [(x-mult*y) % P for x, y in zip(work[j], work[i])]
    assert tuple(tuple(r[:F]) for r in work) == BASIS
    return [tuple(r[F:]) for r in work]


def linear(coeff, values):
    return reduce(add, (mul(c, x) for c, x in zip(coeff, values)), ZERO)


def quadratic(left, right):
    return {(i, j): (mul(left[i], right[j]) if i == j else
                     add(mul(left[i], right[j]), mul(left[j], right[i])))
            for i in range(F) for j in range(i, F)}


def expansion(traces):
    t, x, u, v = traces
    diff = [add(a, scale(b, -1)) for a,b in zip(x,t)]
    xx, tt = quadratic(x, diff), quadratic(t, diff)
    uu, vv, tx = quadratic(u, u), quadratic(v, v), quadratic(t, x)
    keys = list(xx)
    sat = [linear(BASIS[:3], [xx[k], tt[k], add(uu[k], vv[k])]) for k in keys]
    unsat = [add(s, mul(BASIS[3], tx[k])) for k,s in zip(keys,sat)]
    return keys, sat, unsat


def negacyclic(a, b):
    out = [0]*N
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i+j) % N] += x*y*(1 if i+j < N else -1)
    return tuple(out)


def residue(a):
    return reduce(add, (scale(power(W, i), x) for i,x in enumerate(a)), ZERO)


def source_checks():
    one8 = (1,)+(0,)*(N-1)
    x8 = (0,1)+(0,)*(N-2)
    plus = (3,0,1,0,0,0,1,0)
    minus = (3,0,-1,0,0,0,-1,0)
    assert minus == (plus[0],)+tuple(-a for a in reversed(plus[1:]))
    assert negacyclic(plus,minus) == (11,)+(0,)*(N-1)
    assert residue(plus) == ZERO and residue(minus) == scale(ONE, 6)
    # Quotient by the chosen degree-four factor has cardinality 11^4.
    # The factor divides Z^8+1, all of whose roots are primitive 16th.
    factor1=(-1,0,3,0,1); factor2=(-1,0,-3,0,1)
    coeff=[0]*9
    for i,a in enumerate(factor1):
        for j,b in enumerate(factor2):
            coeff[i+j]+=a*b
    assert tuple(a % P for a in coeff) == (1,)+(0,)*7+(1,)
    order=next(j for j in range(1,17) if pow(P,j,16)==1)
    assert order==4 and power(W,8)==scale(ONE,-1) and power(W,16)==ONE
    # Multiplication-by-gamma is an exact similarity of Z^8. Determinant
    # magnitude follows by taking determinants in M^T M=11 I.
    cols = [negacyclic(plus, tuple(int(i==j) for i in range(N))) for j in range(N)]
    assert all(sum(x*y for x,y in zip(a,b))==11*int(i==j)
               for i,a in enumerate(cols) for j,b in enumerate(cols))
    axes = {tuple(sign*v for v in a) for sign in (1,-1) for a in cols}
    assert len(axes)==16 and all(sum(x*x for x in a)==11
                                 and residue(a)==ZERO for a in axes)
    witness = tuple(a+b for a,b in zip(one8,x8))
    assert residue(witness)==(1,1,0,0) and sum(x*x for x in witness)==2
    assert mul(W,residue(witness))==(0,1,1,0)
    return dict(factor_product_integer=coeff,order_of_11_mod_16=order,
                gamma_plus_residue=residue(plus),gamma_minus_residue=residue(minus),
                gamma_product=negacyclic(plus,minus),gram_entries_tested=N*N,
                principal_ideal_index=11**4,zero_residue_ideal_minimum=11,
                signed_axes_in_zero_ideal=len(axes),sat_witness=witness,
                sat_witness_residue=residue(witness),sat_witness_energy=2,
                rotated_witness_residue=mul(W,residue(witness)))


def main():
    crt=source_checks()
    trace_matrix=[[trace(mul(x,y)) for y in BASIS] for x in BASIS]
    dual=inverse(trace_matrix)
    coeffs=[[power(b,P**j) for j in range(F)] for b in dual]
    keys,sat,unsat=expansion(coeffs)
    # Apply the precomputed linear action of Frobenius without assumption
    # about the initial input digits. Check the trace coordinates separately.
    frob=[power(b,P) for b in BASIS]
    roots=[[],[]]
    visited=0
    for a in product(range(P),repeat=F):
        conjugates=[a]
        for j in range(1,F):
            conjugates.append(reduce(add,(scale(b,v) for b,v in zip(frob,conjugates[-1])),ZERO))
        assert [linear(row,conjugates) for row in coeffs]==[scale(ONE,v) for v in a]
        t,x,u,v=a
        direct=(x*(x-t)%P,t*(x-t)%P,(u*u+v*v)%P,0)
        products=[mul(conjugates[i],conjugates[j]) for i,j in keys]
        for k,(co,expected) in enumerate(((sat,direct),(unsat,direct[:3]+(t*x%P,)))):
            result=linear(co,products)
            assert result==expected
            if result==ZERO:
                roots[k].append(a)
        visited+=1
    assert roots==[[(b,b,0,0) for b in range(P)],[ZERO]]
    print(json.dumps(dict(author="Alexander Kolpakov",parameter_count=visited,
         scalar_coordinate_checks=visited*F,packed_value_checks=2*visited,
         distinct_Frobenius_quadratic_terms=len(keys),frobenius_exponents=[P**i for i in range(F)],
         dual_basis=dual,monomial_pairs=keys,packed_coefficients={"S":sat,"U":unsat},
         S_roots=roots[0],U_roots=roots[1],S_nonzero=len(roots[0])-1,
         U_nonzero=len(roots[1])-1,cyclotomic_checks=crt),indent=2))


if __name__=="__main__":
    main()
