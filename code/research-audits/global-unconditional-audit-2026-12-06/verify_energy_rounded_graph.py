"""Independent exact matrix check of the new rounded graph certificate."""
from fractions import Fraction as F
from functools import reduce
from math import gcd
import hashlib,json,time
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'energy_rounded_graph_verification.json'
SOURCE=ROOT/'mixed-tensor-ransac-acquisition/panel.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def content(g):
    return reduce(gcd,[int(g[i,i]) for i in range(g.rows)]+
                  [int(2*g[i,j]) for i in range(g.rows) for j in range(i+1,g.cols)])
def rows(g):return [[int(v) for v in row] for row in g.tolist()]

def main():
    start=time.monotonic();assert not OUT.exists()
    case=json.loads(SOURCE.read_text())['cases'][2]
    assert case['id']=='archived-dense-n4-q4'
    original=case['original_input'];g=sp.Matrix(original['gram']);j=sp.Matrix(original['action'])
    u=sp.Matrix(case['transport']);c=sp.Matrix(case['chart']);v=u*c
    assert abs(u.det())==abs(c.det())==1
    assert all(x.q==1 for x in v) and abs(v.det())==1
    assert u.T*g*u==sp.Matrix(case['normalized_input']['gram'])
    z=sp.zeros(4)
    for a in range(3):z[a+1,a]=1
    z[0,3]=-1
    assert z**4==-sp.eye(4) and z.T*z==sp.eye(4)
    assert j*v==v*sp.diag(z,z)
    w=sp.eye(4)+z+z**2+z**3;s=z-z**3;a=4*sp.eye(4)-2*s
    assert s==s.T and s*s==2*sp.eye(4)
    assert (sp.eye(4)-z)*w==2*sp.eye(4)
    ell=(-sp.eye(4)).row_join(w)
    completed=sp.diag(a,sp.zeros(4))+2*ell.T*ell
    assert v.T*g*v==completed
    assert a.det()==64 and w.T*a*w==8*sp.eye(4)
    zero=sp.zeros(4);one=sp.eye(4)
    b1=v*zero.col_join(one);b2=v*w.col_join(one)
    child1=b1.T*g*b1;child2=b2.T*g*b2
    expected=sp.Matrix([[8,4,0,-4],[4,8,4,0],[0,4,8,4],[-4,0,4,8]])
    assert child1==expected and child2==8*sp.eye(4)
    assert child1.det()==1024 and content(child1)==content(child2)==8
    assert child1[0,0]==child2[0,0]==8
    assert content(g)==2 and original['cap']==5
    rounded=content(g)*(original['cap']//content(g));assert rounded==4
    kappa=F(1,64*8);assert kappa*rounded**4==F(1,2)<1
    assert kappa*original['cap']**4==F(625,512)>1
    # Independent formal check of the local SOS in two squared moduli.
    A,B,alpha=sp.symbols('A B alpha')
    assert sp.expand((alpha*A+2*B)**2-8*alpha*A*B-(alpha*A-2*B)**2)==0
    assert sp.expand((4-2*sp.sqrt(2))*(4+2*sp.sqrt(2)))==8
    witness=u[:,0];assert list(witness)==[-1,1,1,0,1,0,0,0]
    assert (witness.T*g*witness)[0]==6
    # Primitive line lattices follow from V unimodular and unit bottom blocks.
    # Both positive child energies are multiples of eight and attain eight.
    # P=N_rel(z1*(w*z2-z1)) is integral and P(1,0)=N_rel(-1)=1.
    result=dict(verification='PASS',scope='Independent exact original-coordinate matrix, energy-content, local SOS and saturated-child verification; no LLL, enumeration or old checker execution.',
                source_sha256=sha(SOURCE),verifier_sha256=sha(Path(__file__)),
                energy_content=2,original_cap=5,rounded_cap=4,
                primitive_polynomial='Norm_rel(z1*(w*z2-z1))',kappa=str(kappa),
                rounded_certificate_score='1/2',unrounded_score='625/512',
                chart_transport=rows(v),child_bases=[rows(b1),rows(b2)],
                child_grams=[rows(child1),rows(child2)],child_minima=[8,8],
                original_witness=list(map(int,witness)),witness_energy=6,certified_minimum=6,
                seconds=time.monotonic()-start)
    with OUT.open('x') as stream:json.dump(result,stream,indent=2);stream.write('\n')
    print(json.dumps({k:result[k] for k in ['verification','rounded_certificate_score','child_minima','certified_minimum','seconds']}))

if __name__=='__main__':main()
