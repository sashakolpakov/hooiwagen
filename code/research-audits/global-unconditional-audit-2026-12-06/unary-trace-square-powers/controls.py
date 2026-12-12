"""Four symbolic controls, isolated from the acquired main rows."""
from fractions import Fraction as F
from math import factorial
import time
import exact as e
from field import Field
from power_kernel import powers,local_kappa
from readout import quadratic_roots

def run():
    started=time.monotonic();field=Field(2);one=field.one;zero=field.zero;i=field.w
    ident=[[one,zero],[zero,one]]
    fixtures=[('pure_content',ident,(field.scale(one,2),zero,zero)),
              ('balanced_product',ident,(zero,one,zero)),
              ('two_squares',ident,(one,zero,one)),
              ('coupled_complex',[[field.scale(one,2),field.add(one,i)],
                                   [field.sub(one,i),field.scale(one,3)]],(one,i,field.scale(one,2)))]
    out=[]
    for label,h,abc in fixtures:
        ideal=field.ideal(abc);kappa=local_kappa(field,h,abc)
        rec=powers(field,h,abc,kappa,ideal['norm'],1)
        rec.update(id=label,hermitian=h,value_ideal=ideal)
        if label=='pure_content':
            assert ideal['norm']==4
            assert rec['values']==[field.scale(one,4**s) for s in range(9)]
            assert all(x['score']==1 for x in rec['scores'])
        if label=='balanced_product':
            assert rec['values']==[field.scale(one,F(factorial(s)**2,factorial(2*s))) for s in range(9)]
        if label=='two_squares':
            rec['readout']=quadratic_roots(field,*abc)
            assert set(rec['readout']['slopes'])=={i,field.neg(i)}
        if label=='coupled_complex':
            assert kappa==field.scale(one,F(27,16))
            assert rec['delta']==field.scale(one,F(81,256))
            assert rec['values'][2]==field.scale(one,F(621,256))
        out.append(rec)
    return e.encode(dict(status='PASS',cases=out,work=field.counts,seconds=time.monotonic()-started,
                         max_recorded_numeric_bits=e.bits(out)))
