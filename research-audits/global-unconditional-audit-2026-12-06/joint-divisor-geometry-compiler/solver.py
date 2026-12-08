"""Family-specific input-only arithmetic-to-geometry certificate compiler."""
import hashlib,json,time
from itertools import combinations,product
from functools import reduce
from math import gcd
import arithmetic as a
import matrices as mat

def digest(value): return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def factors():
    return [(a.ONE,a.ZERO),(a.ZERO,a.ONE),(a.ONE,a.ONE),(a.ONE,a.g(0,-1)),(a.ONE,a.g(1,-1)),(a.g(1,1),a.ONE)]
def model(m,M):
    n=2*m; S=mat.shift(n); T=mat.power(S,m)
    G=[[0]*(2*n) for _ in range(2*n)]
    for i in range(n):
        for j in range(n):
            G[i][j]=2*M*int(i==j); G[n+i][n+j]=(2*M+1)*int(i==j)
            G[i][n+j]=M*(int(i==j)-T[i][j]); G[n+i][j]=M*(int(i==j)+T[i][j])
    return G,mat.blockdiag(S,S)
def solve(inp):
    started=time.perf_counter(); G=inp['G']; J=inp['J']; d=len(G)
    assert d==len(J) and d%4==0
    assert all(len(row)==d for row in G+J)
    assert all(type(x) is int for row in G+J for x in row)
    n=d//2; m=n//2; assert m>=2 and m&(m-1)==0
    assert G==mat.transpose(G)
    piv=mat.positive_pivots(G)
    assert mat.power(J,n)==mat.neg(mat.eye(d)) and mat.gram(G,J)==G
    j=min(range(d),key=lambda k:(G[k][k],k)); word=[int(k==j) for k in range(d)]; B=mat.energy(G,word)
    content=reduce(gcd,[G[i][i] for i in range(d)]+[2*G[i][j] for i in range(d) for j in range(i)])
    out={'id':inp['id'],'input_sha256':digest(inp),'dimension':d,'n':n,'m':m,'validation':{'positive_pivots':[str(x) for x in piv],'marking_power_minus_identity':True,'marking_isometry':True},'incumbent':{'energy':str(B),'word':word},'energy_content':str(content),'recognized':False,'status':'UNKNOWN','reason':'unsupported metric or marking','counters':{}}
    M=G[0][0]//2
    if G[0][0]%2 or M<=0 or (G,J)!=model(m,M):
        out['seconds']=time.perf_counter()-started; out['max_rational_bits']=a.bit_height(out); return out
    out.update(recognized=True,M=str(M),cap=str(B))
    fs=factors(); out['factors']=[[a.data(x),a.data(y)] for x,y in fs]
    pairs=list(product(range(2),repeat=2))
    fv=[[((a.scalar_residue(c)*x)^(a.scalar_residue(e)*y)) for c,e in fs] for x,y in pairs]
    tests=[]; eligible=[]
    for size in (1,2,3):
        for subset in combinations(range(6),size):
            values=[reduce(lambda x,y:x*y,[row[j] for j in subset],1) for row in fv]
            ok=not any(values); tests.append({'indices':list(subset),'values':values,'eligible':ok})
            if size==3 and ok: eligible.append(subset)
    partitions=[]
    for s in eligible:
        t=tuple(j for j in range(6) if j not in s)
        if t in eligible and s<t: partitions.append([list(s),list(t)])
    assert partitions
    chosen=partitions[0]
    out['first_layer']={'pairs':[list(p) for p in pairs],'factor_values':fv,'tests':tests,'eligible_triples':[list(x) for x in eligible],'partitions':partitions,'selected':chosen}
    rows=[]
    for x,y in product(range(4),repeat=2):
        values=[a.residue_mul(a.scalar_residue(c),x)^a.residue_mul(a.scalar_residue(e),y) for c,e in fs]
        value=reduce(a.residue_mul,values,1)
        rows.append({'x':x,'y':y,'factor_values':values,'product':value})
    assert all(row['product']==0 for row in rows)
    out['second_layer']={'rows':rows,'divisor':a.data(a.g(2)),'tensor_divisor':a.data(a.power(a.g(1,-1),2))}
    x=[a.ZERO]*m; x[0]=a.ONE; x[1]=a.g(-1)
    y=[a.ONE]+[a.ZERO]*(m-1); calibration=[]; norms=[]; updates=0
    for c,e in fs:
        value=a.field_linear(c,x,e,y); z,tr,work=a.determinant(a.multiplication_matrix(value)); updates+=work
        norms.append(z); calibration.append({'element':[a.data(v) for v in value],'norm':a.data(z),'rho_valuation':a.valuation(z),'determinant_transcript':tr,'updates':work})
    productnorm=reduce(a.mul,norms,a.ONE)
    triples=[reduce(a.mul,[norms[j] for j in subset],a.ONE) for subset in chosen]
    assert a.valuation(productnorm)==2 and all(a.valuation(z)==1 for z in triples)
    out['calibration']={'x':[a.data(v) for v in x],'y':[a.data(v) for v in y],'factors':calibration,'product_norm':a.data(productnorm),'product_valuation':a.valuation(productnorm),'selected_triple_norms':[a.data(z) for z in triples],'selected_triple_valuations':[a.valuation(z) for z in triples],'division_by_four_valid':a.integral(a.scale(productnorm,a.Q(1,4)))}
    f=a.factor_polynomial(fs); restricted=a.polynomial_power(f,m); cg,transcript=a.coefficient_gcd(restricted)
    assert a.norm(cg)==1
    out['coefficient']={'base':[a.data(z) for z in f],'restriction':[a.data(z) for z in restricted],'gcd':a.data(cg),'gcd_transcript':transcript,'primitive':True}
    covariance=[[a.ONE,a.g(a.Q(-1,2),a.Q(1,2))],[a.g(a.Q(-1,2),a.Q(-1,2)),a.ONE]]
    K,terms=a.monomial_kernel(6,covariance)
    kappa=a.total(a.mul(a.mul(f[j],a.conj(f[k])),K[j][k]) for j in range(7) for k in range(7))
    assert kappa[1]==0 and kappa[0]>0
    raw=kappa[0]**m*a.Q(B,M)**(6*m); divided=raw/4
    out['kernel']={'degree':6,'covariance':[[a.data(z) for z in row] for row in covariance],'gram':[[a.data(z) for z in row] for row in K],'local_pairing':str(kappa[0]),'raw_score':str(raw),'divided_score':str(divided),'passed':divided<1,'scale_squared':'1/4'}
    children=[]
    if divided<1:
        S=mat.shift(n); T=mat.power(S,m)
        for fi,(c,e) in enumerate(fs):
            aa,bb=a.neg(e),c
            if a.norm(aa)==1: cc,dd=a.ZERO,a.ONE
            else:
                assert a.norm(bb)==1; cc,dd=a.ONE,a.ZERO
            A=mat.combine(aa[0],aa[1],T); C=mat.combine(bb[0],bb[1],T)
            Bline=A+C
            completion=[row+other for row,other in zip(Bline,mat.combine(cc[0],cc[1],T)+mat.combine(dd[0],dd[1],T))]
            det=mat.determinant(completion); assert abs(det)==1
            child=mat.gram(G,Bline); scalar=child[0][0]
            assert child==[[scalar*int(i==j) for j in range(n)] for i in range(n)]
            assert mat.mul(J,Bline)==mat.mul(Bline,S)
            children.append({'factor':fi,'generator':[a.data(aa),a.data(bb)],'basis':Bline,'completion':completion,'completion_determinant':det,'gram':child,'action':S,'minimum':str(scalar),'witness':[row[0] for row in Bline]})
        assert min(int(c['minimum']) for c in children)==B
        out.update(status='EXACT',reason='acquired sparse triple divisions, strict norm cover and six exact children',minimum=str(B))
    else: out['reason']='acquired divisor, but fixed corrected norm score is not strictly below one'
    out['children']=children
    out['counters']={'first_layer_subset_tests':len(tests),'triple_tests':len(list(combinations(range(6),3))),'first_layer_evaluations':len(tests)*4,'triple_evaluations':80,'second_layer_evaluations':len(rows),'field_norm_calls':len(norms),'gaussian_elimination_updates':updates,'kernel_entries':49,'kernel_terms':terms,'kernel_pairing_terms':49,'coefficient_gcd_divisions':len(transcript),'restricted_coefficients':len(restricted),'children':len(children)}
    out['seconds']=time.perf_counter()-started; out['max_rational_bits']=a.bit_height(out)
    return out
