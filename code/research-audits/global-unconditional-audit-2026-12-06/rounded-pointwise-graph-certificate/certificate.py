"""Input-derived scalar arithmetic certificate; no optimizer imported."""
from fractions import Fraction as F
from math import gcd
import hashlib,json,time
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parent
INPUT=ROOT.parent/'mixed-tensor-ransac-acquisition'/'panel.json'
ZERO=(F(0),)*4;ONE=(F(1),F(0),F(0),F(0))
COUNTS=dict(field_multiplications=0,field_inversions=0,relative_norms=0,
            child_lattices=0,child_determinants=0,witness_energy_evaluations=0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def mul(a,b):
    COUNTS['field_multiplications']+=1;out=[F(0)]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[(i+j)%4]+=x*y*(1 if i+j<4 else -1)
    return tuple(out)
def conj(a):return a[0],-a[3],-a[2],-a[1]
def fm(a):return sp.Matrix.hstack(*(sp.Matrix(mul(a,tuple(F(i==j) for i in range(4)))) for j in range(4)))
def inv(a):
    COUNTS['field_inversions']+=1;return tuple(map(F,fm(a).inv()[:,0]))
def relative(a):
    COUNTS['relative_norms']+=1
    return a[0]*a[0]-a[2]*a[2]+2*a[1]*a[3],2*a[0]*a[2]-a[1]*a[1]+a[3]*a[3]
def data(a):return list(map(str,a))
def rows(a):return [[str(v) for v in row] for row in a.tolist()]
def content(g):return gcd(*(int(g[i,j]*(1 if i==j else 2)) for i in range(g.rows) for j in range(i,g.cols)))
def minimum_column(g,basis):
    energies=[]
    for k in range(basis.cols):
        COUNTS['witness_energy_evaluations']+=1;energies.append(int((basis[:,k].T*g*basis[:,k])[0]))
    index=min(range(len(energies)),key=lambda i:energies[i])
    return index,energies[index],basis[:,index],energies

def main():
    started=time.monotonic();case=json.loads(INPUT.read_text())['cases'][2]
    original=case['original_input'];g=sp.Matrix(original['gram']);j=sp.Matrix(original['action'])
    u=sp.Matrix(case['transport']);c=u*sp.Matrix(case['chart']);ci=c.inv()
    assert g==g.T and all(g[:k,:k].det()>0 for k in range(1,9))
    assert j**4==-sp.eye(8) and j.T*g*j==g
    assert abs(c.det())==abs(u.det())==1 and all(v.q==1 for v in c) and all(v.q==1 for v in ci)
    j4=fm((F(0),F(1),F(0),F(0)));assert j*c==c*sp.diag(j4,j4)
    chart_gram=c.T*g*c
    h=[[tuple(F(chart_gram[4*a,4*b+k]) for k in range(4)) for b in range(2)] for a in range(2)]
    assert h[1][0]==conj(h[0][1]) and h[0][0]==conj(h[0][0]) and h[1][1]==conj(h[1][1])
    determinant=add(mul(h[0][0],h[1][1]),neg(mul(h[0][1],h[1][0])));di=inv(determinant)
    hi=[[mul(h[1][1],di),neg(mul(h[0][1],di))],[neg(mul(h[1][0],di)),mul(h[0][0],di)]]
    slope=mul(hi[0][1],inv(hi[0][0]));w=inv(slope)
    assert all(v.denominator==1 for v in w)
    eta_b=add(hi[1][1],neg(mul(mul(hi[0][1],hi[1][0]),inv(hi[0][0]))))
    alpha=inv(hi[0][0]);beta=inv(mul(eta_b,mul(w,conj(w))))
    expected=[[add(alpha,beta),neg(mul(beta,conj(w)))],[neg(mul(beta,w)),mul(beta,mul(w,conj(w)))]]
    assert expected==h
    n=relative(mul(alpha,beta));assert n[1]==0 and n[0]>0
    kappa=1/(16*n[0]);grid=content(g);cap=int(original['cap']);effective=grid*(cap//grid)
    assert kappa*effective**4<1
    primitive_word=c[:,0];assert relative(neg(ONE))==(F(1),F(0))
    mw=fm(w);charts=[sp.zeros(4).col_join(sp.eye(4)),mw.col_join(sp.eye(4))]
    complement=sp.eye(4).col_join(sp.zeros(4));children=[]
    for number,bchart in enumerate(charts):
        COUNTS['child_lattices']+=1;b=c*bchart;completion=c*bchart.row_join(complement)
        assert abs(completion.det())==1 and all(v.q==1 for v in completion)
        assert j*b==b*j4
        child=b.T*g*b;d=int(child.det());COUNTS['child_determinants']+=1
        cg=content(child);root,exact=sp.integer_nthroot(d,4);ceiling=int(root)+(not exact)
        lower=cg*((ceiling+cg-1)//cg)
        index,upper,word,energies=minimum_column(g,b)
        assert lower>effective
        children.append(dict(id=number,chart_basis=rows(bchart),original_basis=rows(b),
            unimodular_completion=rows(completion),action=rows(j4),gram=rows(child),determinant=d,
            energy_content=cg,orbit_determinant_lower_grid=lower,basis_energies=energies,
            witness_column=index,witness=data(word),witness_energy=upper,
            minimum_certified=lower==upper,minimum=upper if lower==upper else None))
    index,upper,word,energies=minimum_column(g,u);lower=effective+grid
    assert upper>=lower
    result=dict(input_sha256=hashlib.sha256(INPUT.read_bytes()).hexdigest(),id=case['id'],
        ordinary_basis=rows(u),original_chart=rows(c),original_chart_inverse=rows(ci),chart_gram=rows(chart_gram),
        hermitian=[[data(v) for v in row] for row in h],inverse_hermitian=[[data(v) for v in row] for row in hi],
        metric_form_change=[[data(ONE),data(ZERO)],[data(neg(ONE)),data(w)]],
        slope=data(slope),w=data(w),alpha=data(alpha),beta=data(beta),norm_alpha_beta=data(n),
        kappa=str(kappa),requested_cap=cap,energy_content=grid,effective_cap=effective,
        certificate_score=str(kappa*effective**4),primitive_polynomial_word=data(primitive_word),
        children=children,witness_column=index,witness=data(word),witness_energy=upper,
        acquired_basis_energies=energies,global_lower_bound=lower,minimum_certified=lower==upper,
        minimum=upper if lower==upper else None,counts=COUNTS,seconds=time.monotonic()-started,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    with (ROOT/'results.json').open('x') as out:json.dump(result,out,indent=2);out.write('\n')
    print(json.dumps(dict(minimum_certified=result['minimum_certified'],minimum=result['minimum'],seconds=result['seconds'])))

if __name__=='__main__':main()
