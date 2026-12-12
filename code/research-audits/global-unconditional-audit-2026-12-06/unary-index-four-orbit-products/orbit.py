"""Original-coordinate four-block chart, complete images and all-rank readout.

No prior experiment is imported; all field normal forms below are exact.
"""
from fractions import Fraction as F
from itertools import permutations
import time
import exact as e
from field import Field

def vec(a):return tuple(map(F,a))
def fmat(a):return [[vec(z) for z in row] for row in a]
def embed(a,n):
    assert n==4*len(a)
    out=[F(0)]*n
    for k,x in enumerate(a):out[4*k]=x
    return tuple(out)
def auto(a,k):
    n=len(a);assert k%2;out=[F(0)]*n
    for j,x in enumerate(a):
        q,r=divmod(j*k,n);out[r]+=x*(-1 if q%2 else 1)
    return tuple(out)
def fpow(f,a,k):
    if k<0:return fpow(f,f.inv(a),-k)
    b=f.one
    while k:
        if k&1:b=f.mul(b,a)
        a=f.mul(a,a);k//=2
    return b

def inverse(f,h):
    k=len(h);a=[list(row)+[f.one if i==j else f.zero for j in range(k)] for i,row in enumerate(h)]
    for j in range(k):
        p=next(i for i in range(j,k) if a[i][j]!=f.zero)
        if p!=j:a[p],a[j]=a[j],a[p]
        inv=f.inv(a[j][j]);a[j]=[f.mul(x,inv) for x in a[j]]
        for i in range(k):
            if i==j:continue
            z=a[i][j]
            if z!=f.zero:a[i]=[f.sub(x,f.mul(z,y)) for x,y in zip(a[i],a[j])]
    out=[row[k:] for row in a]
    assert all(f.total(f.mul(h[i][r],out[r][j]) for r in range(k))==(f.one if i==j else f.zero) for i in range(k) for j in range(k))
    return out

def ordinary_gram(f,h):
    d=f.d;k=len(h)
    return e.mat([[h[i//d][j//d][(j%d-i%d)%d]*(1 if j%d>=i%d else -1)
                   for j in range(k*d)] for i in range(k*d)])
def standard_action(n):
    return e.mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
def rotate(f,a):return tuple(a[1:])+(f.mul(f.w,a[0]),)
def pair(f,a,b,hi):
    return f.total(f.mul(f.mul(a[i],hi[j][i]),f.conj(b[j])) for i in range(4) for j in range(4))
def blocks(column,d):return tuple(vec(column[i*d:(i+1)*d]) for i in range(4))
def value(f,a,x):return f.total(f.mul(t,z) for t,z in zip(a,x))
def left_inverse(b):return (b.transpose()*b).inv()*b.transpose()

def prepare_input(data,counts=None):
    started=time.monotonic();counts=counts if counts is not None else {}
    g=e.mat(data['gram']);j=e.mat(data['action']);n=g.nrows();assert n in (8,32)
    assert g.ncols()==j.nrows()==j.ncols()==n and e.integral(g) and e.integral(j)
    assert g==g.transpose();mu,pivots=e.gs(g)
    assert e.mpow(j,n)==-e.eye(n) and j.transpose()*g*j==g
    d=n//4;f=Field(d,counts);big=Field(n,counts)
    v=e.mat([[int(i==0)] for i in range(n)]);powers=[]
    for _ in range(n):powers.append(e.col(v,0));v=j*v
    ordinary=e.columns(powers);assert ordinary.det()!=0
    order=[4*k+r for r in range(4) for k in range(d)]
    chart=e.columns([powers[k] for k in order]);ci=chart.inv();gc=chart.transpose()*g*chart
    scalar_gram=ordinary.transpose()*g*ordinary;c=tuple(e.frac(scalar_gram[0,k]) for k in range(n))
    assert big.conj(c)==c and big.matrix(c)==scalar_gram
    h=[[tuple(e.frac(gc[r*d,s*d+k]) for k in range(d)) for s in range(4)] for r in range(4)]
    assert all(h[s][r]==f.conj(h[r][s]) for r in range(4) for s in range(4))
    assert ordinary_gram(f,h)==gc
    for r in range(4):
        for s in range(4):
            z=big.mul(c,fpow(big,big.w,r-s));assert tuple(z[::4])==h[r][s]
    action=e.mat([[0]*(4*d) for _ in range(4*d)])
    wm=f.matrix(f.w)
    for r in range(3):
        for k in range(d):action[(r+1)*d+k,r*d+k]=1
    for k in range(d):
        for l in range(d):action[k,3*d+l]=wm[k,l]
    assert j*chart==chart*action
    hi=inverse(f,h);inc_index=min(range(n),key=lambda k:(e.frac(g[k,k]),k))
    word=[int(k==inc_index) for k in range(n)];upper=e.energy(g,word)
    assert upper>0
    return dict(original_input=data,n=n,field_degree=d,m=n//8,chart=dict(matrix=e.rows(chart),inverse=e.rows(ci),
                determinant=e.frac(chart.det()),orbit_order=order,ordinary_orbit=e.rows(ordinary),action=e.rows(action)),
                metric_element=c,hermitian=h,hermitian_inverse=hi,positive_pivots=pivots,
                original_bound=e.lower(g),incumbent=dict(index=inc_index,word=word,energy=upper),
                work=dict(field_calls=dict(counts)),seconds=time.monotonic()-started)

def image_ideal(prepared,a,counts=None):
    started=time.monotonic();f=Field(prepared['field_degree'],counts);ci=e.mat(prepared['chart']['inverse'])
    images=[value(f,a,blocks(e.col(ci,j),f.d)) for j in range(ci.ncols())]
    f.charge('complete_image_ideal_acquisitions');data=e.lattice(images);basis=e.mat(data['basis'])
    f.charge('image_ideal_determinants');norm=abs(e.frac(basis.det()));assert norm>0
    image=e.columns(images);coordinates=basis.inv()*image;assert e.integral(coordinates)
    module_action=basis.inv()*f.matrix(f.w)*basis;assert e.integral(module_action)
    # Equality with the generated image follows from row-HNF acquisition; these
    # records separately bind inclusion and O_F-stability, without saturation.
    data.update(images=images,norm=norm,image_coordinates=e.rows(coordinates),field_action=e.rows(module_action),
                value_ideal=dict(kind='orbit_image_power',exponent=4,norm=norm**4),
                image_seconds=time.monotonic()-started)
    return data

def fock(prepared,a,ideal_norm,cap,counts=None):
    f=Field(prepared['field_degree'],counts);hi=fmat(prepared['hermitian_inverse']);factors=[tuple(a)]
    for _ in range(3):factors.append(rotate(f,factors[-1]))
    covariance=[[pair(f,x,y,hi) for y in factors] for x in factors]
    terms=[]
    for p in permutations(range(4)):
        t=f.one
        for j,k in enumerate(p):t=f.mul(t,covariance[j][k])
        terms.append(t);f.charge('four_factor_permanent_terms')
    kappa=f.scale(f.total(terms),F(1,24));norm=f.real_norm(kappa);m=prepared['m']
    score=norm*F(cap**(4*m),1)/F(ideal_norm)**4
    return dict(factors=factors,covariance=covariance,permanent_terms=terms,kappa=kappa,
                kappa_real_norm=norm,score=score,passes=score<1,term_count=24)

def safe_bounds(g,action,degree):
    """Valid for any integral positive marked module, including rank three."""
    assert e.integral(g) and e.integral(action);e.gs(g);n=g.nrows()
    assert n%degree==0 and e.mpow(action,degree)==-e.eye(n) and action.transpose()*g*action==g
    smith=e.ints(g).snf();invariants=[abs(int(smith[i,i])) for i in range(n)]
    assert all(x>0 for x in invariants) and all(b%a==0 for a,b in zip(invariants,invariants[1:]))
    delta=1
    for x in invariants[:degree]:delta*=x
    grid=e.grid(g);root=e.ceil_root(delta,degree);orbit_bound=((root+grid-1)//grid)*grid
    diag=[e.frac(g[i,i]) for i in range(n)];radii=[sum(abs(e.frac(g[i,j])) for j in range(n) if i!=j) for i in range(n)]
    gap=min(x-y for x,y in zip(diag,radii));support=min(min(diag),2*gap) if gap>0 else F(0)
    support_grid=((int(support)+grid-1)//grid)*grid if support>0 else 0
    lower=max(grid,orbit_bound,support_grid)
    return dict(field_degree=degree,ordinary_rank=n,smith_invariants=invariants,determinantal_divisor=delta,
                orbit_root_ceiling=root,energy_grid=grid,orbit_grid_lower=orbit_bound,
                gershgorin=dict(diagonal=diag,row_radii=radii,gap=gap,least_diagonal=min(diag),
                               support_lower=support,grid_lower=support_grid),lower=lower)

def child_readout(prepared,a,counts=None):
    started=time.monotonic();f=Field(prepared['field_degree'],counts);n=prepared['n'];d=f.d
    g=e.mat(prepared['original_input']['gram']);j=e.mat(prepared['original_input']['action']);chart=e.mat(prepared['chart']['matrix'])
    a=tuple(vec(z) for z in a);pivot=next(i for i,z in enumerate(a) if z!=f.zero);free=[i for i in range(4) if i!=pivot]
    fm=[[f.zero for _ in free] for _ in range(4)]
    for k,i in enumerate(free):fm[i][k]=f.one;fm[pivot][k]=f.neg(f.div(a[i],a[pivot]))
    raw=e.mat([[0]*(3*d) for _ in range(n)])
    for r in range(4):
        for s in range(3):
            block=f.matrix(fm[r][s])
            for k in range(d):
                for l in range(d):raw[r*d+k,s*d+l]=block[k,l]
    original_raw=chart*raw;sat=e.saturation(original_raw);basis=e.mat(sat['basis'])
    smith=e.ints(basis).snf();primitive=[abs(int(smith[k,k])) for k in range(3*d)];assert primitive==[1]*(3*d)
    ci=e.mat(prepared['chart']['inverse']);li=left_inverse(basis)
    field_action=li*e.mpow(j,4)*basis;assert e.integral(field_action) and basis*field_action==e.mpow(j,4)*basis
    gram=basis.transpose()*g*basis;bound=safe_bounds(gram,field_action,d)
    ji=-e.mpow(j,n-1);assert e.integral(ji) and ji*j==e.eye(n)
    children=[];best=None;factor=a
    for k in range(4):
        transport=e.mpow(ji,k);b=transport*basis;assert e.integral(b)
        assert b.transpose()*g*b==gram and e.mpow(j,4)*b==b*field_action
        coordinates=ci*b
        for col in range(3*d):assert value(f,factor,blocks(e.col(coordinates,col),d))==f.zero
        index=min(range(3*d),key=lambda t:(e.frac(gram[t,t]),t));word=[int(x) for x in e.col(b,index)]
        energy=e.energy(g,word);assert any(word) and energy==e.frac(gram[index,index]) and energy>=bound['lower']
        witness=dict(column=index,word=word,energy=energy)
        children.append(dict(index=k,basis=e.rows(b),factor=factor,transport_power=-k,witness=witness,
                             lower=bound['lower'],metric_equals_representative=True))
        if best is None or energy<best['energy']:best=dict(child=k,**witness)
        factor=rotate(f,factor)
    out=dict(coefficients=a,pivot=pivot,free_coordinates=free,field_kernel=fm,raw_chart_basis=e.rows(raw),
             raw_original_basis=e.rows(original_raw),saturation=sat,smith_primitive=primitive,
             gram=e.rows(gram),field_action=e.rows(field_action),bounds=bound,children=children,
             best_witness=best,seconds=time.monotonic()-started)
    if e.integral(original_raw):
        index_matrix=li*original_raw;assert e.integral(index_matrix)
        out['raw_index']=abs(e.frac(index_matrix.det()))
    return out
