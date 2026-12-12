"""Fixed exact pointwise calculations; imports no acquisition or checker."""
from fractions import Fraction as F
from math import gcd,lcm,isqrt
import hashlib,json,time
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'mixed-tensor-ransac-acquisition'/'panel.json'
ZERO=(F(0),)*4;ONE=(F(1),F(0),F(0),F(0))
GI=(F(0),F(1))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def mul(a,b):
    out=[F(0)]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[(i+j)%4]+=x*y*(1 if i+j<4 else -1)
    return tuple(out)
def conj(a):return a[0],-a[3],-a[2],-a[1]
def inv(a):
    columns=[mul(a,tuple(F(i==j) for i in range(4))) for j in range(4)]
    return tuple(map(F,sp.Matrix(columns).T.inv()[:,0]))
def gm(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def relative(a):return a[0]*a[0]-a[2]*a[2]+2*a[1]*a[3],2*a[0]*a[2]-a[1]*a[1]+a[3]*a[3]
def scale(a,c):return tuple(c*x for x in a)
def compositions(total,width):
    if width==1:yield(total,);return
    for head in range(total,-1,-1):
        for tail in compositions(total-head,width-1):yield(head,)+tail
def iadd(a,b):return a[0]+b[0],a[1]+b[1]
def imul(a,b):
    values=[x*y for x in a for y in b];return min(values),max(values)
def iscale(a,c):return (a[0]*c,a[1]*c) if c>=0 else (a[1]*c,a[0]*c)
def sqrtq(value):
    assert value>=0
    denominator=1<<80;k=isqrt((value.numerator*denominator*denominator)//value.denominator)
    lo=F(k,denominator);hi=lo if lo*lo==value else F(k+1,denominator)
    assert lo*lo<=value<=hi*hi
    return lo,hi
def isqrt_interval(value):
    assert value[0]>=0
    return sqrtq(value[0])[0],sqrtq(value[1])[1]
def embedding(a,sign,sqrt2):
    assert a[2]==0 and a[3]==-a[1]
    return iadd((a[0],a[0]),iscale(sqrt2,sign*a[1]))
def data(a):return list(map(str,a))
def normalize(values):
    denominator=lcm(*(v.denominator for row in values for v in row))
    integers=[int(denominator*v) for row in values for v in row]
    content=gcd(*integers);assert content
    gg=(0,0);steps=[]
    for index,value in enumerate(values):
        if gg[0]*gg[0]+gg[1]*gg[1]==1:break
        a=gg;b=tuple(int(denominator*x) for x in value)
        while b!=(0,0):
            norm=b[0]*b[0]+b[1]*b[1]
            quotient=(F(a[0]*b[0]+a[1]*b[1],norm),F(a[1]*b[0]-a[0]*b[1],norm))
            q=tuple((x+F(1,2)).numerator//(x+F(1,2)).denominator for x in quotient)
            r=add(a,neg(gm(q,b)))
            assert r[0]*r[0]+r[1]*r[1]<norm
            steps.append(dict(value_index=index,a=a,b=b,quotient=q,remainder=r))
            a,b=b,r
        gg=a
    norm=gg[0]*gg[0]+gg[1]*gg[1];assert norm
    scalar=(F(denominator*gg[0],norm),F(-denominator*gg[1],norm))
    assert all(x.denominator==1 for value in values for x in gm(scalar,value))
    return F(denominator*denominator,norm),dict(denominator=denominator,integer_value_gcd=content,
        rational_scaling=str(F(denominator,content)),gaussian_gcd=list(gg),gaussian_scaling=data(scalar),
        gaussian_scaling_squared_norm=str(F(denominator*denominator,norm)),euclidean_steps=steps,
        gaussian_values_sha256=hashlib.sha256(json.dumps([data(x) for x in values]).encode()).hexdigest())
def comparison(interval):
    score=iscale(interval,F(625))
    return dict(kappa_interval=data(interval),cap_power_score_interval=data(score),
        strict_test='PASS' if score[1]<1 else ('FAIL' if score[0]>=1 else 'UNRESOLVED'))

def main():
    start=time.monotonic();source=json.loads(SOURCE.read_text());case=source['cases'][2]
    assert case['id']=='archived-dense-n4-q4' and case['original_input']['cap']==5
    h=[[tuple(map(F,v)) for v in row] for row in case['inverse_hermitian']]
    ci=[[F(x) for x in row] for row in case['chart_inverse']]
    points=[p for total in range(5) for p in compositions(total,8)];assert len(points)==495
    words=[]
    for p in points:
        coordinates=[sum(x*y for x,y in zip(row,p)) for row in ci]
        words.append((tuple(coordinates[:4]),tuple(coordinates[4:])))
    def eta(a,b):
        result=ZERO
        for i in range(2):
            for j in range(2):result=add(result,mul(mul(a[i],h[j][i]),conj(b[j])))
        return result
    def values_for(a,b):
        return [gm(relative(add(mul(a[0],x),mul(a[1],y))),relative(add(mul(b[0],x),mul(b[1],y)))) for x,y in words]
    factors=[[ONE,scale(ONE,-F(a))] for a in range(3)]+[[ZERO,ONE]]
    candidates=[(f'grid_{a}_{b}',factors[a],factors[b]) for a in range(4) for b in range(a+1,4)]
    for pivot in range(2):
        other=1-pivot;a=[ZERO,ZERO];a[pivot]=ONE
        b=[ZERO,ZERO];b[other]=ONE;b[pivot]=neg(mul(h[pivot][other],inv(h[pivot][pivot])))
        assert eta(a,b)==ZERO
        candidates.append((f'orthogonal_pivot_{pivot}',a,b))
    sqrt2=sqrtq(F(2));results=[]
    for name,a,b in candidates:
        ea,eb,eab=eta(a,a),eta(b,b),eta(a,b)
        aa=mul(ea,eb);bb=mul(eab,conj(eab));bound=(F(1),F(1));locals=[]
        for sign in (1,-1):
            ai,bi=embedding(aa,sign,sqrt2),embedding(bb,sign,sqrt2)
            root=isqrt_interval(imul(ai,bi))
            local=iscale(iadd(iadd(ai,bi),iscale(root,F(2))),F(1,4))
            bound=imul(bound,local);locals.append(data(local))
        factor,evidence=normalize(values_for(a,b));bound=iscale(bound,factor)
        results.append(dict(id=name,forms=[[data(v) for v in a],[data(v) for v in b]],
            eta_aa=data(ea),eta_bb=data(eb),eta_ab=data(eab),A=data(aa),cross_square=data(bb),
            local_pointwise_intervals=locals,integer_value_scaling_squared_norm=str(factor),normalization=evidence,**comparison(bound)))
    # J H_minus^T J^T is the two-by-two adjugate. All arithmetic is in E.
    hm=[[tuple((-1)**k*x for k,x in enumerate(v)) for v in row] for row in h]
    adj=[[hm[1][1],neg(hm[0][1])],[neg(hm[1][0]),hm[0][0]]]
    matrix=[[add(mul(h[i][0],adj[0][j]),mul(h[i][1],adj[1][j])) for j in range(2)] for i in range(2)]
    trace=add(matrix[0][0],matrix[1][1]);det=add(mul(matrix[0][0],matrix[1][1]),neg(mul(matrix[0][1],matrix[1][0])))
    assert trace[1:]==det[1:]==ZERO[1:]
    disc=trace[0]**2-4*det[0];root=sqrtq(disc)
    lam=iscale(iadd((trace[0],trace[0]),root),F(1,2));bound=iscale(imul(lam,lam),F(1,16))
    values=[]
    for x,y in words:
        a,b=(x[0],x[2]),(x[1],x[3]);c,d=(y[0],y[2]),(y[1],y[3])
        determinant=add(gm(a,d),neg(gm(b,c)))
        p=gm((F(0),F(-1)),gm(determinant,determinant))
        A0,A2=relative(x),relative(y)
        F1=add(neg(gm(a,c)),gm(GI,gm(b,d)))
        assert p==add(gm(A0,A2),neg(gm(F1,F1)))
        values.append(p)
    factor,evidence=normalize(values);bound=iscale(bound,factor)
    conic=dict(singular_squared_matrix=[[data(v) for v in row] for row in matrix],
        trace=str(trace[0]),determinant=str(det[0]),discriminant=str(disc),
        largest_eigenvalue_interval=data(lam),integer_value_scaling_squared_norm=str(factor),
        normalization=evidence,identity_points=495,**comparison(bound))
    output=dict(source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        input_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),conic=conic,pairs=results,
        counts=dict(pair_candidates=8,old_dictionary_pairs=6,input_derived_orthogonal_pairs=2,
                    simplex_points=495,polynomial_value_normalizations=9,gaussian_product_values=4455),
        seconds=time.monotonic()-start)
    with (ROOT/'results.json').open('x') as out:json.dump(output,out,indent=2);out.write('\n')
    print(json.dumps(dict(seconds=output['seconds'],conic=conic['strict_test'],pairs=[(r['id'],r['strict_test'],r['integer_value_scaling_squared_norm']) for r in results])))

if __name__=='__main__':main()
