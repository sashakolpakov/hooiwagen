"""Same public-line certificate, generic exact strict-search GP backend."""
from fractions import Fraction
from math import isqrt
from time import perf_counter
from sympy import Matrix
from solver import saturate_line,integral,mul_matrix
from gp_exact_search import solve as inner_solve


def solve_public(n,Q,H,node_limit=100000,timeout=20):
    started=perf_counter();H=tuple(int(x)%Q for x in H)
    U=tuple(Fraction(h,Q).limit_denominator(isqrt(Q)) for h in H)
    rho=tuple(Fraction(h)-Q*u for h,u in zip(H,U))
    line=saturate_line(n,Q,H,rho);det=line['determinant']
    report=dict(degree=n,modulus_bits=Q.bit_length(),reconstruction_denominator=line['denominator'],
                saturated_ideal_index=line['ideal_index'],line_gram_determinant=det,covolume_gate=det<Q**n,
                preprocessing_seconds=perf_counter()-started)
    if not report['covolume_gate']:return dict(report,status='declined_covolume_gate'),line,None
    inner=inner_solve(integral(line['G']),node_limit=node_limit,timeout=timeout)
    word=tuple(int(x) for x in line['F']*Matrix(inner['witness']));x,y=word[:n],word[n:];mu=inner['incumbent']
    assert any(word) and sum(v*v for v in word)==mu
    assert all(int(v)%Q==0 for v in mul_matrix(H)*Matrix(x)-Matrix(y))
    certified=inner['status']=='complete' and mu**n*det<=Q**(2*n)
    report.update(status='global_certified' if certified else 'global_unproved',inner_status=inner['status'],
                  inner_reason=inner['reason'],minimum=mu if certified else None,incumbent=mu,witness=[x,y],
                  global_certificate=certified,strict_off_line_separation=certified and mu**n*det<Q**(2*n),
                  inner=inner,physical_witness_checks='PASS',total_seconds=perf_counter()-started)
    return report,line,(x,y)
