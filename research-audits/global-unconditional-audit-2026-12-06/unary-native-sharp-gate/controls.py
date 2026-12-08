"""Four symbolic intrinsic directions; no main-case information is supplied."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from gate import Gate

def run(roots,publish):
    started=time.monotonic();field=Field(16);h=[[field.one,field.zero],[field.zero,field.one]]
    kernel=field.kernel(h)['kernel'];gate=Gate(h,kernel,roots)
    theta=field.add(field.w,field.conj(field.w));scalar=field.add(field.scale(field.one,2),theta)
    rows=[('S_boundary',field.one,field.zero,field.one,1),('P_pass',field.zero,field.one,field.one,-1),
          ('S_plus_2w2P_mixed',field.one,field.scale(field.mul(field.w,field.w),2),field.one,1),
          ('nonconstant_scalar_P',field.zero,scalar,scalar,-1)]
    records=[]
    for index,(name,a,b,generator,expected) in enumerate(rows):
        ideal=field.ideal([generator]);record=gate.evaluate(a,b,ideal['norm'],1)
        record.update(index=index,id=name,ideal=ideal,generator=generator)
        if index==0:
            assert record['final_sign']==0 and record['normalized_score']==gate.big.one
            assert all(x['sign']==0 for x in record['selected'])
        elif index in (1,3):
            assert record['final_sign']==-1 and record['normalized_score']==gate.big.scale(gate.big.one,F(1,4**8))
        else:assert record['final_sign']==1 and [x['sign'] for x in record['selected']]==[1,1,1,-1,-1,-1,-1,-1]
        if index==3:
            p8=[2,0,-16,0,20,0,-8,0,1];value=sum(c*(-2)**j for j,c in enumerate(p8))
            assert value==2 and ideal['norm']==4
            record['symbolic_norm']=dict(real_polynomial=p8,at_minus_two=value,absolute_norm=4,
                                         multiplication_determinant=e.frac(field.matrix(generator).det()))
            assert record['symbolic_norm']['multiplication_determinant']==4
        record['work_after']=gate.work();publish(record);records.append(record)
    return dict(status='PASS',count=4,control_ids=[r['id'] for r in records],context=gate.context,work=gate.work(),
                ideal_field_calls=field.counts,internal_seconds=time.monotonic()-started)
