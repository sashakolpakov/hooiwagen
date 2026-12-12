"""Four fixed algebraic controls; never imported by the main solver."""
import time
import exact as e
from field import Field
from search import search

def run():
    started=time.monotonic();field=Field(4);m=e.vstack(2*e.eye(4),e.mat([[0]*4 for _ in range(4)]))
    sat=e.saturation(m);assert e.mat(sat['basis'])==e.vstack(e.eye(4),e.mat([[0]*4 for _ in range(4)]))
    delta=field.mul(field.sub(field.one,field.w),field.sub(field.one,field.w));trace=[]
    rr=field.square_roots(delta,trace)
    slopes=[field.scale(field.add(field.add(field.one,field.w),r),e.F(1,2)) for r in rr]
    assert set(slopes)=={field.one,field.w}
    no_trace=[];nonsquare=field.square_roots(field.w,no_trace);assert nonsquare==[]
    g=e.mat([[5,4,0,0],[4,5,0,0],[0,0,3,1],[0,0,1,3]])
    searched=search(g,3,2,10000,identity_basis=True);assert searched['status']=='complete' and searched['energy']==2
    return e.encode(dict(status='PASS',fractional=dict(matrix=e.rows(m),saturation=sat),
                square=dict(discriminant=delta,trace=trace,slopes=slopes),
                nonsquare=dict(discriminant=field.w,trace=no_trace,roots=nonsquare),
                tree=dict(gram=e.rows(g),search=searched),work=field.counts,
                seconds=time.monotonic()-started))
