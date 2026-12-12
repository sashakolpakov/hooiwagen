"""Conditional recovery from noisy, bounded UNIFORM global-shell moments.

The moment source is SUPPLIED, not constructed. SymPy is used only for exact
rational matrix algebra and polynomial/Sturm arithmetic. No floating eigensolver,
SVP oracle, or cold-Gaussian sampler is used. Invalid data and capped trials
return failure; they are never global-minimum or NO certificates.
"""
from fractions import Fraction as Q
from functools import partial
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random, SystemRandom
import hashlib
import json
import time

import sympy as sp

from arithmetic_descent import PLUS, MINUS
from scalar_schur import (add, congruence, identity, inverse, matmul,
                          matrix_vector, power, scale, shift_matrix, transpose)
from weak_scalar_collapse import psd_certificate
from ramified_shell import sparse_ball


def mean_moment(points, degree):
    size, rows = len(points), len(points[0])
    return {index: sum((Q(prod_feature(v, index)) for v in points), Q(0))/size
            for index in product(range(rows), repeat=degree)}


def prod_feature(v, index):
    value = 1
    for i in index:
        value *= v[i]
    return value


def recover_rational(estimate, max_denominator, error):
    """The complete bounded-denominator interval, with no hidden numerator loop."""
    estimate, error = Q(estimate), Q(error)
    if error <= 0 or max_denominator < 1 or 2*max_denominator**2*error>=1:
        return None
    candidates = set()
    for denominator in range(1, max_denominator+1):
        center = estimate*denominator+Q(1,2)
        numerator = center.numerator//center.denominator
        value = Q(numerator, denominator)
        if abs(value-estimate) < error:
            candidates.add(value)
    return next(iter(candidates)) if len(candidates) == 1 else None


def qfraction(value):
    return Q(int(value.p), int(value.q))


def sympy_matrix(a):
    return sp.Matrix([[sp.Rational(Q(x).numerator, Q(x).denominator) for x in row] for row in a])


def positive_primitive(polynomial):
    """Remove rational content by a POSITIVE factor, preserving every sign."""
    denominator,integer=polynomial.clear_denoms(convert=True)
    if denominator<0:
        integer=-integer
    content,primitive=integer.primitive()
    if content<0:
        primitive=-primitive
    return primitive.set_domain(sp.QQ)


def primitive_sturm(polynomial):
    """Sign-equivalent Sturm sequence with normalized subresultant heights."""
    first=positive_primitive(polynomial)
    sequence=[first]
    second=first.diff()
    if second.is_zero:
        return sequence
    sequence.append(positive_primitive(second))
    while True:
        remainder=-sequence[-2].rem(sequence[-1])
        if remainder.is_zero:
            return sequence
        sequence.append(positive_primitive(remainder))


def positive_square_roots(polynomial, expected_count):
    """Exact polynomial-time extraction for the promised simple square roots.

    Invalid polynomials are rejected. Sturm bisection, rather than general
    factorization or scanning integers up to the root bound, makes the
    operation count polynomial in degree and coefficient bit length.
    """
    x=polynomial.gen
    linear=sp.Poly(x,x,domain=sp.QQ)
    polynomial=sp.Poly(polynomial,x,domain=sp.QQ)
    while polynomial.degree()>0 and polynomial.nth(0)==0:
        polynomial=polynomial.exquo(linear)
    if polynomial.degree()!=expected_count:
        return None
    result=[]
    while polynomial.degree()>0:
        sequence=primitive_sturm(polynomial)
        if sequence[-1].degree()>0:
            return None

        def variations(point):
            signs=[]
            for item in sequence:
                value=item.eval(sp.Rational(point.numerator,point.denominator))
                if value:
                    signs.append(1 if value>0 else -1)
            return sum(a!=b for a,b in zip(signs,signs[1:]))

        coefficients=[abs(qfraction(c/polynomial.LC())) for c in polynomial.all_coeffs()[1:]]
        bound=1+max(coefficients,default=Q(0))
        left=Q(0)
        right=Q(bound.numerator//bound.denominator+1)
        if polynomial.eval(int(right))==0:
            candidate=right
        else:
            if variations(left)-variations(right)!=polynomial.degree():
                return None
            candidate=None
            while right-left>=Q(1,2):
                middle=(left+right)/2
                if polynomial.eval(sp.Rational(middle.numerator,middle.denominator))==0:
                    candidate=middle
                    break
                if variations(left)-variations(middle)>0:
                    right=middle
                else:
                    left=middle
            if candidate is None:
                candidate=Q(-((-left.numerator)//left.denominator))
        if candidate<=0 or candidate.denominator!=1 or polynomial.eval(int(candidate))!=0:
            return None
        root=isqrt(candidate.numerator)
        if root*root!=candidate:
            return None
        result.append((candidate,root))
        polynomial=polynomial.exquo(sp.Poly(x-int(candidate),x,domain=sp.QQ))
    return result


def complete_recovery(g, j, n, frame, bound, height, estimates, max_trials=16, seed=None,
                      coset_anchor=None):
    """Recover vectors from supplied bounded-observable estimates.

    Degree k observable is clip(prod((Uv)_i)/height^(k/2), -1, 1).
    Correctness/completeness requires estimates of the UNIFORM GLOBAL shell
    in the supplied occupied Gaussian scalar coset. The exact final checks
    validate actual vectors, not the global nature of the supplied moments.
    """
    d, rows = len(g), len(frame)
    bound, height = Q(bound), Q(height)
    if d < 1 or rows < d or not isinstance(n,int) or n < 2 or n & (n-1) or d % n or bound <= 0 or height <= 0:
        return {"status":"INVALID_CERTIFICATE"}
    if any(len(row)!=d for row in g) or len(j)!=d or any(len(row)!=d for row in j) or any(len(row)!=d for row in frame):
        return {"status":"INVALID_CERTIFICATE"}
    if any(Q(x).denominator!=1 for matrix in (g,j,frame) for row in matrix for x in row):
        return {"status":"INVALID_CERTIFICATE"}
    g,j,frame=(tuple(tuple(int(x) for x in row) for row in matrix) for matrix in (g,j,frame))
    if g!=transpose(g) or power(j,n)!=scale(-1,identity(d)) or congruence(g,j)!=g:
        return {"status":"INVALID_CERTIFICATE"}
    if coset_anchor is not None:
        if len(coset_anchor)!=d or any(Q(x).denominator!=1 for x in coset_anchor):
            return {"status":"INVALID_CERTIFICATE","reason":"invalid Gaussian coset anchor"}
        coset_anchor=tuple(int(x) for x in coset_anchor)
    if not isinstance(max_trials,int) or max_trials<0:
        return {"status":"INVALID_CERTIFICATE"}
    gram=matmul(transpose(frame),frame)
    try:
        left_inverse=matmul(inverse(gram),transpose(frame))
    except (StopIteration, ZeroDivisionError):
        return {"status":"INVALID_CERTIFICATE"}
    if not psd_certificate(add(scale(height/bound,g),scale(-1,gram)))["ok"]:
        return {"status":"INVALID_CERTIFICATE"}
    assert matmul(left_inverse,frame)==identity(d)
    image_metric=matmul(transpose(left_inverse),matmul(g,left_inverse))
    # This is the finite precision gate formalized in IntegerMomentRecovery.
    epsilon=Q(1,16*d*d*height*height)
    raw_error=Q(1,16*d*d)
    recovered={}
    for degree in (2,4):
        tensor={}
        required=set(product(range(rows),repeat=degree))
        if set(estimates.get(degree,{}))!=required:
            return {"status":"INVALID_DATA","reason":"incomplete tensor"}
        for index in required:
            value=Q(estimates[degree][index])
            if abs(value)>1+epsilon:
                return {"status":"INVALID_DATA","reason":"unbounded observable estimate"}
            exact=recover_rational(value*height**(degree//2),2*d,raw_error)
            if exact is None:
                return {"status":"INVALID_DATA","reason":"no unique rational moment"}
            tensor[index]=exact
        recovered[degree]=tensor
    second,fourth=recovered[2],recovered[4]
    second_matrix=tuple(tuple(second[i,k] for k in range(rows)) for i in range(rows))
    if second_matrix!=transpose(second_matrix):
        return {"status":"INVALID_DATA","reason":"asymmetric covariance"}
    rank=sympy_matrix(second_matrix).rank()
    if not 1<=rank<=d:
        return {"status":"INVALID_DATA","reason":"empty or invalid covariance rank"}
    trace2=sum(image_metric[i][k]*second[i,k] for i in range(rows) for k in range(rows))
    trace4=sum(image_metric[i][k]*image_metric[l][m]*fourth[i,k,l,m]
               for i,k,l,m in product(range(rows),repeat=4))
    if trace2<=0:
        return {"status":"INVALID_DATA","reason":"nonpositive trace"}
    minimum=trace4/trace2
    if minimum<=0 or minimum>bound or minimum.denominator!=1:
        return {"status":"INVALID_DATA","reason":"energy outside threshold"}
    normalization=trace2/rank
    rng=SystemRandom() if seed is None else Random(seed)
    quarterturn=power(j,n//2)
    # A candidate anchor is checked only after reconstruction; this routine
    # does not infer global occupation from successful tensor decomposition.
    for trial in range(max_trials):
        label=tuple(rng.randrange(4*d*d+1) for _ in range(rows))
        contracted=tuple(tuple(sum(fourth[i,k,l,m]*label[l]*label[m]
                                    for l,m in product(range(rows),repeat=2))
                               for k in range(rows)) for i in range(rows))
        operator=scale(1/normalization,matmul(contracted,image_metric))
        matrix=sympy_matrix(operator)
        eigenvalues=positive_square_roots(matrix.charpoly().as_poly(),rank)
        good=True
        if eigenvalues is None:
            continue
        image_vectors=[]
        for eigenvalue,square_root in eigenvalues:
            kernel=(matrix-sp.Rational(eigenvalue.numerator,eigenvalue.denominator)*sp.eye(rows)).nullspace()
            if len(kernel)!=1:
                good=False
                break
            direction=tuple(qfraction(x) for x in kernel[0])
            pairing=sum(a*b for a,b in zip(label,direction))
            if not pairing:
                good=False
                break
            v=tuple(square_root*x/pairing for x in direction)
            if not all(x.denominator==1 for x in v):
                good=False
                break
            v=tuple(int(x) for x in v)
            image_vectors.extend([v,tuple(-x for x in v)])
        if not good or len(set(image_vectors))!=2*rank:
            continue
        if any(mean_moment(image_vectors,k)!=recovered[k] for k in (2,4)):
            continue
        vectors=[matrix_vector(left_inverse,v) for v in image_vectors]
        if any(any(Q(x).denominator!=1 for x in v) for v in vectors):
            continue
        vectors=[tuple(int(x) for x in v) for v in vectors]
        if any(matrix_vector(frame,v)!=y or sum(v[i]*g[i][k]*v[k] for i,k in product(range(d),repeat=2))!=minimum
               for v,y in zip(vectors,image_vectors)):
            continue
        anchor=vectors[0] if coset_anchor is None else tuple(coset_anchor)
        if any(any(x%2 for x in matrix_vector(add(identity(d),scale(-1,quarterturn)),
                                              tuple(a-b for a,b in zip(v,anchor)))) for v in vectors):
            continue
        return {"status":"RECOVERED","minimum":minimum,"vectors":tuple(sorted(vectors)),
                "image_vectors":tuple(sorted(image_vectors)),"shell_size":2*rank,
                "trial_count":trial+1,"normalized_observable_error":epsilon,
                "raw_moment_error":raw_error,"all_moments_replayed_exactly":True,
                "original_integrality_energy_and_gaussian_coset_verified":True,
                "global_minimality_from_supplied_shell_access_only":True}
    return {"status":"RECOVERY_FAILED","reason":"invalid data or capped contraction trials"}


def noisy_estimates(points,height,d):
    height=Q(height)
    epsilon=Q(1,16*d*d*height*height)
    result={}
    for degree in (2,4):
        exact=mean_moment(points,degree)
        result[degree]={index:value/height**(degree//2)+
                       epsilon*Q((sum((i+1)*x for i,x in enumerate(index))%5)-2,16)
                       for index,value in exact.items()}
    return result


def jsonable(value):
    if isinstance(value,Q):
        return [value.numerator,value.denominator]
    if isinstance(value,dict):
        return {str(k):jsonable(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):
        return [jsonable(v) for v in value]
    return value


def main():
    started=time.monotonic()
    # Reproducible finite replay; algorithm default uses fresh random labels.
    recover=partial(complete_recovery,seed=114)
    cases=[]
    for exponent in (1,32,128,512):
        change,back=power(PLUS,exponent),power(MINUS,exponent)
        assert matmul(change,back)==identity(4)
        g=congruence(identity(4),change)
        j=matmul(back,matmul(shift_matrix(4),change))
        u=change+(change[0],)
        image=( (1,0,0,0,1),(-1,0,0,0,-1),(0,0,1,0,0),(0,0,-1,0,0) )
        expected=tuple(sorted(matrix_vector(back,v[:4]) for v in image))
        result=recover(g,j,4,u,1,2,noisy_estimates(image,2,4),
                                 coset_anchor=matrix_vector(back,(1,0,0,0)))
        assert result['status']=='RECOVERED' and result['vectors']==expected
        cases.append({'unit_exponent':exponent,'input_gram_bits':max(abs(x).bit_length() for row in g for x in row),
                      'output_coordinate_bits':max(abs(x).bit_length() for v in expected for x in v),
                      'result':result})
    # A genuinely noncanonical large-shear action, degree8, same exact frame
    # principle. The supplied image moments remain tiny rational numbers.
    d=8
    change=[list(row) for row in identity(d)]
    change[0][1]=10**300+13
    change=tuple(map(tuple,change))
    back=inverse(change)
    g=congruence(identity(d),change)
    j=matmul(back,matmul(shift_matrix(d),change))
    u=change+(change[0],)
    image=[]
    for i in (0,4):
        for sign in (-1,1):
            v=tuple(sign*int(k==i) for k in range(d))
            image.append(v+(v[0],))
    sheared=recover(g,j,8,u,1,2,noisy_estimates(image,2,d),
                              coset_anchor=matrix_vector(back,(1,)+(0,)*7))
    assert sheared['status']=='RECOVERED'
    expected=tuple(sorted(matrix_vector(back,v[:d]) for v in image))
    assert sheared['vectors']==expected
    empty={k:{index:Q(0) for index in product(range(4),repeat=k)} for k in (2,4)}
    invalid=recover(identity(4),shift_matrix(4),4,identity(4),1,1,empty)
    assert invalid['status']=='INVALID_DATA'
    assert recover_rational(Q(1,2),1,1) is None
    variable=sp.Symbol('t')
    for expression,count in [(variable**2-2,2),(variable+1,1),(variable-Q(1,4),1),
                              ((variable-4)**2,2)]:
        assert positive_square_roots(sp.Poly(expression,variable),count) is None
    huge=(2**256+1)**2
    extracted=positive_square_roots(sp.Poly(variable**3*(variable-4)*(variable-huge),variable),2)
    assert extracted is not None and sorted(x[0] for x in extracted)==[4,huge]
    # Correct moments of an occupied shell ABOVE B must not yield acceptance.
    short_image=((1,0,0,0),(-1,0,0,0),(0,0,1,0),(0,0,-1,0))
    above=recover(scale(2,identity(4)),shift_matrix(4),4,identity(4),1,1,
                            noisy_estimates(short_image,1,4))
    assert above['status']=='INVALID_DATA'
    capped=recover(identity(4),shift_matrix(4),4,identity(4),1,1,
                             noisy_estimates(short_image,1,4),max_trials=0)
    assert capped['status']=='RECOVERY_FAILED'
    wrong_coset=recover(identity(4),shift_matrix(4),4,identity(4),1,1,
                                  noisy_estimates(short_image,1,4),coset_anchor=(0,1,0,0))
    assert wrong_coset['status']=='RECOVERY_FAILED'
    bad_anchor=recover(identity(4),shift_matrix(4),4,identity(4),1,1,
                        noisy_estimates(short_image,1,4),coset_anchor=())
    assert bad_anchor['status']=='INVALID_CERTIFICATE'
    bad_frame=recover(identity(4),shift_matrix(4),4,((1,0,0),)*4,1,1,empty)
    assert bad_frame['status']=='INVALID_CERTIFICATE'
    # Exact finite-window Gibbs diagnostic: weights2^(-64*q) (beta=64log2)
    # on the selected Gaussian coset, retaining also nonminimum shells.
    # This checks recovery from thermal expectations; it is not a sampler
    # or evaluation algorithm for an unknown lattice's full partition sum.
    quarterturn=power(shift_matrix(4),2)
    membership=add(identity(4),scale(-1,quarterturn))
    window=[v for v in sparse_ball(4,5)
            if all(x%2==0 for x in matrix_vector(membership,tuple(a-b for a,b in zip(v,(1,0,0,0)))))]
    weights=[Q(1,2**(64*sum(x*x for x in v))) for v in window]
    normalizer=sum(weights)
    thermal={}
    for degree in (2,4):
        thermal[degree]={index:sum(weight*prod_feature(v,index) for v,weight in zip(window,weights)
                                   if sum(x*x for x in v)<=4)/normalizer/4**(degree//2)
                         for index in product(range(4),repeat=degree)}
    thermal_result=recover(identity(4),shift_matrix(4),4,identity(4),1,4,
                                     thermal,coset_anchor=(1,0,0,0))
    assert thermal_result['status']=='RECOVERED' and thermal_result['vectors']==tuple(sorted(short_image))
    report={'all_checks_passed':True,'sympy_version':sp.__version__,
            'eigenvalue_extraction':{'method':'positive-primitive Sturm bisection and exact integer-square tests',
                                    'large_root_bits':huge.bit_length(),'invalid_polynomial_cases':4,
                                    'numeric_integer_root_scan_used':False},
            'large_unit_cases':cases,'large_noncanonical_shear':sheared,
            'empty_data_rejected':invalid,'above_threshold_shell_rejected':above,
            'capped_trials_are_failure':capped,'wrong_gaussian_coset_rejected':wrong_coset,
            'malformed_anchor_rejected':bad_anchor,'malformed_frame_rejected':bad_frame,
            'finite_thermal_window':{'window_points':len(window),'inverse_temperature_over_log2':64,
                                     'full_partition_or_sampler_claimed':False,'result':thermal_result},
            'moment_factory_implemented':False,'exact_svp_algorithm_implemented':False,
            'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'elapsed_seconds':round(time.monotonic()-started,3)}
    Path(__file__).with_suffix('.json').write_text(json.dumps(jsonable(report),indent=2)+'\n')
    print(json.dumps({'all_checks_passed':True,'large_unit_exponents':[x['unit_exponent'] for x in cases],
                      'maximum_input_gram_bits':max(x['input_gram_bits'] for x in cases),
                      'moment_factory_implemented':False,'elapsed_seconds':report['elapsed_seconds']}))


if __name__=='__main__':
    main()
