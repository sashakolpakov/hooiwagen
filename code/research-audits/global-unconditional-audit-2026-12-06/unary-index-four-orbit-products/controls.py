"""Four predeclared exact controls; no main candidate is used to select them."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from orbit import prepare_input,image_ideal,fock,child_readout,blocks,value,rotate,vec
from gate import Gate

def run(panel,roots,emit):
    started=time.monotonic();refs=[]
    for item in panel['controls']:
        index=item['index'];counts={};prepared=prepare_input(item['original_input'],counts);n=prepared['n'];d=prepared['field_degree']
        f=Field(d,counts);a=(f.one,f.zero,f.zero,f.zero);transport=None
        if index==2:
            physical=e.mat(item['physical_transport'])*e.mat(prepared['chart']['matrix'])
            target=e.mat([[physical[4*k,l] for l in range(n)] for k in range(d)])
            a=tuple(e.col(target,r*d) for r in range(4))
            recovered=e.mat([[0]*n for _ in range(d)])
            for r in range(4):
                block=f.matrix(a[r])
                for k in range(d):
                    for l in range(d):recovered[k,r*d+l]=block[k,l]
            assert recovered==target and a==(f.one,f.zero,f.zero,f.scale(f.w,2))
            assert abs(F(prepared['chart']['determinant']))==257
            transport=dict(physical_chart=e.rows(physical),target_map=e.rows(target),recovered_map=e.rows(recovered))
        elif index==3:a=(f.one,f.w,f.zero,f.zero)
        ideal=image_ideal(prepared,a,counts);assert ideal['norm']==1
        gate=Gate(prepared,roots[str(n//2)],counts);decision=gate.evaluate(a,ideal['norm'],item['original_input']['cap'])
        diagnostic=fock(prepared,a,ideal['norm'],item['original_input']['cap'],counts)
        child=None;boundary=None
        if index==0:
            assert decision['final_sign']==0 and all(x['decision']['sign']==0 for x in decision['comparisons'])
            word=[int(k<4) for k in range(n)];g=e.mat(item['original_input']['gram']);ci=e.mat(prepared['chart']['inverse'])
            x=blocks(e.col(ci*e.mat([[z] for z in word]),0),d);product=f.one;current=a
            for _ in range(4):product=f.mul(product,value(f,current,x));current=rotate(f,current)
            assert product!=f.zero and abs(e.frac(f.matrix(product).det()))==1 and e.energy(g,word)==4
            boundary=dict(word=word,energy=4,product_value=product,value_norm=1)
        elif index in (1,2):
            assert decision['final_sign']==-1 and decision['reduced_score']==gate.big.scale(gate.big.one,F(1,2))
            assert diagnostic['kappa']==f.scale(f.one,F(1,24)) and diagnostic['score']==F(2,3)
            child=child_readout(prepared,a,counts)
            if index==2:assert child['raw_index']==257
        else:
            assert decision['final_sign']==1
            assert [x['winner'] for x in decision['selected']]==[0,3,1,3]
            assert [x['real_exponent'] for x in decision['selected']]==[1,19,21,23]
        record=dict(index=index,id=item['id'],input=item,prepared=prepared,coefficients=a,transport=transport,
                    image_ideal=ideal,gate=decision,fock=diagnostic,child=child,boundary_witness=boundary,
                    status='PASS',work=gate.work())
        refs.append(emit(record))
    return dict(status='PASS',completed_indices=list(range(4)),records=refs,seconds=time.monotonic()-started)
