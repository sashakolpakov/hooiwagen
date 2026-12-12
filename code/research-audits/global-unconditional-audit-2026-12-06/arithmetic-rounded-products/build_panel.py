"""Public ideal/basis arithmetic only; no shortest-vector computation."""
import hashlib,json
from pathlib import Path
from exact import *

HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
SOURCES=[ROOT/'mixed-tensor-ransac-acquisition/panel.json',ROOT/'generic-unitary-theta/main_fixtures.json']
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def action(n):
    return matrix([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
def coupled(n):
    s=action(n);i=eye(n)
    return vstack(hstack(3*i+s+s.transpose(),i),hstack(i,2*i))
def ideal(n,p,r):
    assert pow(r,n,p)==p-1
    rows=[[0]*n for _ in range(n)];rows[0][0]=p
    for j in range(1,n):
        t=pow(r,j,p);t=t-p if t>p//2 else t
        rows[0][j]=-t;rows[j][j]=1
    return matrix(rows)
def build():
    cases=[];provenance=[]
    def append(name,n,g,j,description):
        integer(g);integer(j);assert g==g.transpose() and j.transpose()*g*j==g and power(j,n)==-eye(2*n)
        gs(g);cases.append(dict(id=name,n=n,G=mrows(g),J=mrows(j)))
        provenance.append(dict(id=name,description=description,determinant=str(g.det())))
    old=json.loads(SOURCES[0].read_text())['cases'][2]['original_input']
    append('regression-n4-q4',4,matrix(old['gram']),matrix(old['action']),'Original dense graph only; no inherited chart, relations or witness.')
    for n,name in [(8,'coupled-free-n8')]:append(name,n,coupled(n),blockdiag(action(n),action(n)),'Public moderate coupled metric K_n.')
    for n,q,h,k,name in [(8,4,[2,1,-1,0,1,2,0,-1],eye(16),'dense-graph-n8-q4'),
                         (16,8,[((5*j+3)%7)-3 for j in range(16)],coupled(16),'coupled-graph-n16-q8')]:
        f=Field(n,Work());b=vstack(hstack(eye(n),matrix([[0]*n for _ in range(n)])),hstack(f.matrix(tuple(map(F,h))),q*eye(n)))
        j=blockdiag(action(n),action(n));append(name,n,b.transpose()*k*b,b.inv()*j*b,'Public graph module; construction uses no SVP.')
    for n,p,r,k,name in [(8,17,3,coupled(8),'finite-index-n8-p17'),(16,97,28,blockdiag(eye(16),4*eye(16)),'finite-index-n16-p97')]:
        b=blockdiag(ideal(n,p,r),eye(n));j=blockdiag(action(n),action(n))
        append(name,n,b.transpose()*k*b,b.inv()*j*b,'P_p direct sum R, public evaluation-congruence basis; no freeness claim.')
    fixture=json.loads(SOURCES[1].read_text())['fixtures'][0];den=int(fixture['basis_denominator'])
    u=matrix(fixture['basis_numerator'])*fmpq(1,den);gu=u.transpose()*u;ju=u.inv()*action(32)*u
    integer(gu);integer(ju);assert gu.det()==1
    append('nonfree-U193-plus-scaled-R',32,blockdiag(gu,8*eye(32)),blockdiag(ju,action(32)),
           'Unitary U193=P193/bar(P193), ordinary class order17, plus R with weight8.')
    append('nonfree-U193-plus-U193',32,blockdiag(gu,gu),blockdiag(ju,ju),
           'Unitary determinant-one direct sum; Steinitz class [U193]^2 nontrivial.')
    return dict(cases=cases,source_hashes={str(p.relative_to(ROOT)):sha(p) for p in SOURCES}),dict(
        cases=provenance,U193=dict(basis=mrows(u),gram=mrows(gu),action=mrows(ju),gram_determinant=str(gu.det())),
        class_source='../EXPLICIT_DEGREE32_DESCENT_OBSTRUCTION.md',scope='No minimum or shortest witness is passed to the processor.')
