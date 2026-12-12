"""Exact binary quadratic powers via the reviewed two-invariant recurrence."""
from fractions import Fraction as F
MENU=(2,4,8)

def local_kappa(field,h,abc):
    k=field.kernel(h)['monomial_kernel']
    return field.total(field.mul(field.mul(abc[i],k[i][j]),field.conj(abc[j])) for i in range(3) for j in range(3))

def powers(field,h,abc,kappa,ideal_norm,cap,base_score=None):
    a,b,c=abc
    det=field.sub(field.mul(h[0][0],h[1][1]),field.mul(h[0][1],h[1][0]))
    det_a=field.sub(field.mul(a,c),field.scale(field.mul(b,b),F(1,4)))
    delta=field.div(field.mul(det_a,field.conj(det_a)),field.mul(det,det))
    assert field.conj(kappa)==kappa and field.conj(delta)==delta
    seq=[field.one,kappa];steps=[]
    for s in range(1,8):
        coefficient=F(4*s*s,(2*s-1)*(2*s+1))
        term=field.sub(field.mul(kappa,seq[s]),field.scale(field.mul(delta,seq[s-1]),coefficient))
        seq.append(term);steps.append(dict(s=s,coefficient=coefficient));field.charge('power_recurrence_updates')
    if base_score is None:base_score=field.real_norm(kappa)*cap**field.d/ideal_norm
    scores=[]
    for s in MENU:
        norm=field.real_norm(seq[s]);den=ideal_norm**s;exponent=field.d*s
        score=norm*cap**exponent/den
        scores.append(dict(power=s,norm_T=norm,value_ideal_norm_power=den,cap_exponent=exponent,
                           score=score,naive_score=base_score**s,accepted=score<1))
        field.charge('power_score_tests')
    return dict(quadratic=abc,metric_determinant=det,quadratic_determinant=det_a,
                kappa=kappa,delta=delta,values=seq,steps=steps,ideal_norm=ideal_norm,
                cap=cap,base_score=base_score,scores=scores)
