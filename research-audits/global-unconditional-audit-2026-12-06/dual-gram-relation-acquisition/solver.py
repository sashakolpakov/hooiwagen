"""Input-only fixed-degree norm-image acquisition; no reference fixtures read."""
import hashlib
import json
import sys
import time
import sympy as sp
from flint import fmpz_mat
import arithmetic as ar
from family_selector import select

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)


def field_matrix(element,j4):
    return sum((sp.Rational(x.numerator,x.denominator)*j4**i for i,x in enumerate(element)),sp.zeros(4))


def field_chart(action):
    j4=sp.zeros(4)
    for i in range(3):j4[i+1,i]=1
    j4[0,3]=-1
    first=sp.eye(8)[:,0]
    block=sp.Matrix.hstack(*(action**k*first for k in range(4)))
    assert block.rank()==4
    tests=0
    for index in range(1,8):
        tests+=1;vector=sp.eye(8)[:,index]
        if sp.Matrix.hstack(block,vector).rank()==4:continue
        chart=sp.Matrix.hstack(block,*(action**k*vector for k in range(4)))
        assert chart.det()!=0 and action*chart==chart*sp.diag(j4,j4)
        return chart,j4,index,tests
    raise ValueError('two field orbits not found')


def hermitian(gram):
    h=[[tuple(ar.F(gram[4*i,4*j+k]) for k in range(4)) for j in range(2)] for i in range(2)]
    assert h[1][0]==ar.conjugate(h[0][1])
    assert h[0][0]==ar.conjugate(h[0][0]) and h[1][1]==ar.conjugate(h[1][1])
    det=ar.add(ar.mul(h[0][0],h[1][1]),ar.neg(ar.mul(h[0][1],h[1][0])))
    invdet=ar.inverse(det)
    inverse=[[ar.mul(h[1][1],invdet),ar.neg(ar.mul(h[0][1],invdet))],
             [ar.neg(ar.mul(h[1][0],invdet)),ar.mul(h[0][0],invdet)]]
    powers=[tuple(ar.F(i==k) for i in range(4)) for k in range(4)]
    for i in range(8):
        for j in range(8):
            value=ar.mul(ar.mul(powers[i%4],h[i//4][j//4]),ar.conjugate(powers[j%4]))[0]
            assert value==gram[i,j]
    return h,inverse


def balanced_kernel(inverse,alphas,multipliers):
    out=[[ar.F(0)]*25 for _ in range(25)];calls=0
    for i,alpha in enumerate(alphas):
        for j in range(i,25):
            beta=ar.conjugate(alphas[j])
            eta=ar.add(inverse[0][0],ar.neg(ar.mul(inverse[1][0],beta)))
            eta=ar.add(eta,ar.neg(ar.mul(alpha,inverse[0][1])))
            eta=ar.add(eta,ar.mul(ar.mul(alpha,inverse[1][1]),beta))
            value=ar.norm(eta)*multipliers[i]*multipliers[j]
            out[i][j]=out[j][i]=value;calls+=1
    return ar.smatrix(out),calls


def primitive_image(columns):
    full=sp.Matrix(columns).T
    rr,den,rank=fmpz_mat([[int(v) for v in row] for row in full.T.tolist()]).rref()
    pivot_rows=[]
    for i in range(rank):
        pivot_rows.append(next(j for j in range(rr.ncols()) if rr[i,j]!=0))
    small=full[pivot_rows,:]
    hn,ut=fmpz_mat([[int(v) for v in row] for row in small.T.tolist()]).hnf(True)
    h=sp.Matrix([[int(v) for v in row] for row in hn.tolist()])
    u=sp.Matrix([[int(v) for v in row] for row in ut.tolist()])
    assert abs(int(ut.det()))==1 and u*small.T==h
    nonzero=[i for i in range(25) if any(h[i,j] for j in range(rank))]
    assert len(nonzero)==rank
    zero=[i for i in range(25) if i not in nonzero]
    lifts=u[nonzero,:].T
    assert full*u[zero,:].T==sp.zeros(full.rows,len(zero))
    return full,small,lifts,dict(rank=int(rank),physical_rows=pivot_rows,
        coordinate_matrix=ar.rows(small),hnf=ar.rows(h),hnf_transform=ar.rows(u),
        nonzero_rows=nonzero,lifts=ar.rows(lifts),physical_basis=ar.rows(full*lifts))


def solve(case):
    start=time.monotonic();g=sp.Matrix(case['gram']);j=sp.Matrix(case['action']);cap=case['cap']
    assert g.shape==(8,8) and j.shape==(8,8) and cap>=0
    assert all(v.q==1 for v in j)
    assert g==g.T and j**4==-sp.eye(8) and j.T*g*j==g
    assert all(g[:i,:i].det()>0 for i in range(1,9))
    chart,j4,second,chart_tests=field_chart(j);cinv=chart.inv();gc=chart.T*g*chart
    h,hinv=hermitian(gc)
    monomials=list(ar.compositions(4,8));grid=[(a,b) for a in range(5) for b in range(5)]
    alphas=[(ar.F(a),ar.F(0),ar.F(b),ar.F(0)) for a,b in grid]
    columns=[];multipliers=[]
    for alpha in alphas:
        linear=sp.Matrix.hstack(sp.eye(4),-field_matrix(alpha,j4))*cinv
        col,multiplier=ar.primitive_column(ar.norm_polynomial(linear),monomials)
        columns.append(col);multipliers.append(multiplier)
    kernel,kernel_calls=balanced_kernel(hinv,alphas,multipliers)
    full,small,lifts,image=primitive_image(columns)
    image_gram=lifts.T*kernel*lifts
    setup=time.monotonic()-start
    llstart=time.monotonic();ll=ar.exact_lll(ar.frows(image_gram));lltime=time.monotonic()-llstart
    transform=sp.Matrix(ll['transform']);reduced=ar.smatrix(ll['gram'])
    assert abs(transform.det())==1 and transform*image_gram*transform.T==reduced
    reduced_lifts=lifts*transform.T
    scales=dict(canonical=sp.Rational(32,3),circle=sp.Integer(4),balanced=sp.Integer(1))
    vectors=[];modes={};selectors=[];cache={}
    for i in range(image['rank']):
        norm=reduced[i,i];assert norm>0
        norms={name:str(scale*norm) for name,scale in scales.items()}
        passed={name:bool(scale*norm*cap**4<1) for name,scale in scales.items()}
        vectors.append(dict(index=i,integer_lift=[int(x) for x in reduced_lifts[:,i]],
            physical_coefficients=[int(x) for x in full*reduced_lifts[:,i]],norms=norms,passes=passed))
    for name in scales:
        indices=tuple(i for i,v in enumerate(vectors) if v['passes'][name])
        if indices not in cache:
            cache[indices]=len(selectors)
            relation_rows=[vectors[i]['integer_lift'] for i in indices]
            selected=select(case,chart,small,list(map(sp.Rational,multipliers)),relation_rows)
            selected['relation_vector_indices']=list(indices);selectors.append(selected)
        modes[name]=dict(relation_count=len(indices),relation_vector_indices=list(indices),selector_index=cache[indices])
    result=dict(id=case['id'],input=case,
        input_sha256=hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest(),
        chart=ar.rows(chart),chart_inverse=ar.rows(cinv),chart_second_index=second,
        chart_gram=ar.rows(gc),hermitian=[[[str(v) for v in e] for e in row] for row in h],
        inverse_hermitian=[[[str(v) for v in e] for e in row] for row in hinv],
        monomials=monomials,grid=grid,columns=columns,multipliers=list(map(str,multipliers)),
        balanced_kernel=ar.rows(kernel),image=image,image_gram=ar.rows(image_gram),
        lll=dict(status=ll['status'],transform=ll['transform'],gram=ar.rows(reduced),
                 mu=[[str(v) for v in row] for row in ll['mu']],pivots=list(map(str,ll['pivots'])),
                 counts=ll['counts'],seconds=lltime),vectors=vectors,modes=modes,selectors=selectors,
        counts=dict(chart_candidate_tests=chart_tests,physical_norm_expansions=25,
                    field_kernel_norm_calls=kernel_calls,hnf_calls=1,lll_calls=1,
                    selector_calls=len(selectors)),setup_seconds=setup,seconds=time.monotonic()-start)
    def bits(values):
        values=[ar.F(v) for v in values]
        return max((max(abs(v.numerator).bit_length(),v.denominator.bit_length()) for v in values),default=0)
    result['written_bits']=dict(input_gram=bits(g),input_action=bits(j),chart=bits(chart),
        chart_inverse=bits(cinv),primitive_columns=bits(full),balanced_kernel=bits(kernel),
        hnf_transform=bits(sp.Matrix(image['hnf_transform'])),image_gram=bits(image_gram),
        returned_lifts=bits(reduced_lifts),returned_polynomials=bits(full*reduced_lifts))
    return result
