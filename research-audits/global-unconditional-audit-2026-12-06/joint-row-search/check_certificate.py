"""Separate exact replay of primitivity, rational PSD and witness assertions.

Does not import the discovery code or a numerical optimization package.
See independent_trace_check.py for the separate image-price/group audit.
"""
from fractions import Fraction
from math import lcm
from pathlib import Path
import hashlib,json
from flint import fmpz_mat
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

HERE=Path(__file__).resolve().parent

def convolution(a,b):
 n=len(a)
 return [sum(a[j]*b[(i-j)%n]*(1 if j<=i else -1) for j in range(n)) for i in range(n)]

def multiplication(a):
 n=len(a)
 return Matrix(n,n,lambda i,j: a[(i-j)%n]*(1 if j<=i else -1))

def check(case):
 H=case['public_H_centered'];n=len(H);rows=case['rows'];zs=[Fraction(z) for z in case['charges']]
 assert all(z>=0 for z in zs)
 groups={};terms=[]
 for row,z in zip(rows,zs):
  A=multiplication(row['a']);B=multiplication(row['b'])
  assert abs(hermite_normal_form(A.row_join(B)).det())==1
  group=row['group'];groups[group]=groups.get(group,Fraction(0))+z
  if z:
   R=A.row_join(B);terms.append((z/row['d'],R.T*R))
 D=lcm(*(c.denominator for c,A in terms))
 residual=[[D*int(i==j)-sum(int(D*c)*int(A[i,j]) for c,A in terms) for j in range(2*n)] for i in range(2*n)]
 # Positive leading minors prove positive definiteness; this verifier would
 # decline a semidefinite endpoint rather than use numerical tolerances.
 minors=[int(fmpz_mat([row[:k] for row in residual[:k]]).det()) for k in range(1,2*n+1)]
 assert all(d>0 for d in minors)
 bound=sum(groups.values())-max(groups.values())
 assert bound==Fraction(case['verified_bound'])
 x,y=case['witness'];Q=16 if n in [4,8] else 4
 assert any(x+y) and sum(v*v for v in x+y)==case['incumbent']
 assert all((a-b)%Q==0 for a,b in zip(convolution(H,x),y))
 assert (case['status']=='certified')==(bound>case['incumbent']-1)
 return dict(name=case['name'],rows=len(rows),active_rows=len(terms),primitivity=True,
             exact_positive_definite_residual=True,verified_bound=str(bound),witness=True,status='PASS')

if __name__=='__main__':
 data=json.loads((HERE/'results.json').read_text())
 out=dict(results_sha256=hashlib.sha256((HERE/'results.json').read_bytes()).hexdigest(),
          checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),cases=[check(c) for c in data['cases']])
 (HERE/'independent_certificate_results.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
