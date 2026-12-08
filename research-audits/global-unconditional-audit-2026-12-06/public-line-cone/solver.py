"""Public-row reconstruction + saturated ideal + exact marked unary search.

Passing certificates are unconditional. Neither candidate coverage nor inner
solver runtime is uniform on arbitrary input. No QP runtime claim.
"""
from fractions import Fraction
from math import isqrt,lcm
from pathlib import Path
import sys
from time import perf_counter
from flint import fmpz_mat
from sympy import Matrix,eye
from sympy.matrices.normalforms import hermite_normal_form

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'global-orbit-cone'))
from orbit_cone_v2 import solve as unary_solve


def mul_matrix(a):
    n=len(a)
    return Matrix(n,n,lambda i,j:a[(i-j)%n]*(1 if i>=j else -1))


def integral(a):
    assert all(x.q==1 for x in a)
    return tuple(tuple(int(a[i,j]) for j in range(a.cols)) for i in range(a.rows))


def saturate_line(n,Q,H,rho):
    """Exact line module for ANY rational rho; no short-line promise is used."""
    if n<2 or n&(n-1) or Q<2 or len(H)!=n or len(rho)!=n:
        raise ValueError('Require dyadic n>=2, Q>=2 and n coefficients')
    H=tuple(int(v) for v in H)
    rho=tuple(Fraction(v) for v in rho)
    U=tuple((Fraction(h)-r)/Q for h,r in zip(H,rho))
    d=lcm(*(u.denominator for u in U))
    MU=mul_matrix(U); MH=mul_matrix(H); MR=mul_matrix(rho)
    A=(d*MU).applyfunc(int)
    C=hermite_normal_form((d*eye(n)).row_join(A.T))
    B=d*C.inv().T
    assert B.shape==(n,n)
    integral(B); integral(MU*B)
    F=B.col_join(MR*B)
    integral(F)
    assert MH*B-MR*B==Q*MU*B
    G=F.T*F
    gram=integral(G)
    shift=(-eye(n)[-1:,:]).col_join(eye(n)[:-1,:])
    J=B.inv()*shift*B
    integral(J)
    assert J.T*G*J==G
    det=int(fmpz_mat(gram).det())
    index=abs(int(B.det()))
    assert det>0 and index>0
    return {'B':B,'F':F,'G':G,'J':J,'determinant':det,'ideal_index':index,
            'U':U,'rho':rho,'denominator':d,'H':H,'Q':Q,'n':n}


def solve_candidate(n,Q,H,rho,node_limit=100000,time_limit=10,require_covolume_gate=True):
    """Certify a global minimum only after completed unary solve and exact bound."""
    started=perf_counter()
    line=saturate_line(n,Q,H,rho)
    B,F,G,J,det=(line[k] for k in ['B','F','G','J','determinant'])
    report={'degree':n,'modulus_bits':Q.bit_length(),'reconstruction_denominator':line['denominator'],
            'saturated_ideal_index':line['ideal_index'],'line_gram_determinant':det,
            'covolume_gate':det<Q**n,'preprocessing_seconds':perf_counter()-started}
    if require_covolume_gate and not report['covolume_gate']:
        return dict(report,status='declined_covolume_gate'),line,None
    inner=unary_solve(integral(G),integral(J),n,mode='lex',node_limit=node_limit,time_limit=time_limit)
    word=tuple(int(v) for v in F*Matrix(inner['witness']))
    x,y=word[:n],word[n:]
    assert any(word) and sum(v*v for v in word)==inner['incumbent']
    assert all(int(v)%Q==0 for v in mul_matrix(H)*Matrix(x)-Matrix(y))
    mu=inner['incumbent']
    global_pass=inner['status']=='complete' and mu**n*det<=Q**(2*n)
    strict=global_pass and mu**n*det<Q**(2*n)
    report.update(status='global_certified' if global_pass else 'global_unproved',
                  inner_status=inner['status'],inner_reason=inner['reason'],incumbent=mu,
                  minimum=mu if global_pass else None,witness=[x,y],global_certificate=global_pass,
                  strict_off_line_separation=strict,inner_counts=inner['counts'],
                  unary_preparation_seconds=inner['preparation_seconds'],
                  cone_setup_seconds=inner['cone_setup_seconds'],enumeration_seconds=inner['enumeration_seconds'],
                  retained_leaves=inner['retained_leaves'],inner_shell_size=len(inner['shell']),
                  physical_witness_checks='PASS',total_seconds=perf_counter()-started)
    return report,line,(x,y)


def solve_public(n,Q,H,node_limit=100000,time_limit=10):
    """One input-only nearest-rational candidate; a decline makes no global claim."""
    H=tuple(int(v)%Q for v in H)
    U=tuple(Fraction(v,Q).limit_denominator(isqrt(Q)) for v in H)
    rho=tuple(Fraction(h)-Q*u for h,u in zip(H,U))
    return solve_candidate(n,Q,H,rho,node_limit=node_limit,time_limit=time_limit)
