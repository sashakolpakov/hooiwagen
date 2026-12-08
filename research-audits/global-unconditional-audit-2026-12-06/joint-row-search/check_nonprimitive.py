"""Independent exact image-witness and optimistic-ceiling replay."""
from fractions import Fraction
from pathlib import Path
from time import perf_counter
import hashlib,json
from flint import fmpz_mat
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
HERE=Path(__file__).resolve().parent

def conv(a,b):
 n=len(a);out=[0]*n
 for i in range(n):
  for j in range(n):out[(i+j)%n]+=a[i]*b[j]*(-1 if i+j>=n else 1)
 return out

def mult(a):
 n=len(a)
 return Matrix(n,n,lambda i,j:a[(i-j)%n]*(1 if i>=j else -1))

def check(case):
 started=perf_counter();H=case['H'];Q=case['Q'];n=len(H);images=case['images'];rows=case['rows'];proofs=[]
 for image in images:
  C=Matrix(image['basis']);assert C.shape==(n,n) and abs(int(C.det()))==image['index']
  reduced=fmpz_mat([[int(v) for v in row] for row in C.T.tolist()]).lll(delta=.99,eta=.51,gram='exact')
  v=min(([int(x) for x in row] for row in reduced.tolist()),key=lambda w:sum(x*x for x in w))
  coordinates=C.inv()*Matrix(v)
  assert any(v) and all(q.q==1 for q in coordinates)
  energy=sum(x*x for x in v);assert energy<=image['upper']
  proofs.append(dict(witness=v,basis_coordinates=[int(x) for x in coordinates],energy=energy,upper=image['upper']))
 for row in rows:
  residue=[a+b for a,b in zip(row['a'],conv(row['b'],H))]
  C=hermite_normal_form(mult(residue).row_join(Q*mult(row['b'])))
  assert C==Matrix(images[row['image']]['basis'])
  assert row['d']==images[row['image']]['upper']
  assert row['norm']==sum(x*x for x in row['a']+row['b'])
 comparisons=0
 for i,row in enumerate(rows):
  for other in rows[:i]:
   proportional=conv(row['a'],other['b'])==conv(other['a'],row['b'])
   assert proportional==(row['group']==other['group']);comparisons+=1
 beta={}
 for row in rows:
  g=row['group'];r=Fraction(row['norm'],row['d']);beta[g]=min(beta.get(g,r),r)
 total=Fraction(0);ceiling=Fraction(0);best_k=0
 for k,r in enumerate(sorted(beta.values()),1):
  total+=r;candidate=Fraction(2*(k-1))/total
  if candidate>ceiling:ceiling=candidate;best_k=k
 assert ceiling==Fraction(case['optimistic_trace_ceiling'])
 assert (ceiling>case['incumbent']-1)==case['can_reach_incumbent_threshold']
 return dict(name=case['name'],rows=len(rows),image_witnesses=proofs,group_comparisons=comparisons,
             optimistic_trace_ceiling=str(ceiling),best_group_count=best_k,
             image_svp_calls=0,status='PASS',seconds=perf_counter()-started)

if __name__=='__main__':
 path=HERE/'nonprimitive_assessment_results.json'
 out=dict(results_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          cases=[check(c) for c in json.loads(path.read_text())['cases']])
 (HERE/'nonprimitive_independent_results.json').write_text(json.dumps(out,indent=2)+'\n')
 for case in out['cases']:print(case['name'],case['status'],case['optimistic_trace_ceiling'],len(case['image_witnesses']),round(case['seconds'],3))
