"""Bounded public-row discovery; numerical SDP proposals, exact certificates."""
from collections import Counter
from fractions import Fraction
from math import ceil,floor,lcm
from time import perf_counter
from flint import fmpz_mat,fmpz_poly
from sympy import Matrix,eye,zeros
from sympy.matrices.normalforms import hermite_normal_form


def multiply(a,b):
 n=len(a);c=[0]*n
 for i,u in enumerate(a):
  for j,v in enumerate(b):c[(i+j)%n]+=u*v*(1 if i+j<n else -1)
 return c

def mm(a):
 n=len(a)
 return Matrix(n,n,lambda i,j:a[(i-j)%n]*(1 if i>=j else -1))

def valuation(a,n,cap):
 if not any(a):return cap
 a=list(a);v=0
 while v<cap:
  z=a[0]-sum(a[1:])
  if z%2:break
  out=[z//2]
  for c in a[1:]:out.append(out[-1]+c)
  a=out;v+=1
 return v

def rotate(a,k):
 n=len(a);out=[0]*n
 for i,x in enumerate(a):
  q,j=divmod(i+k,n);out[j]=x*(-1 if q%2 else 1)
 return tuple(out)

def canonical(a,b):
 n=len(a)
 return min(rotate(a,k)+rotate(b,k) for k in range(2*n))

def primitive(a,b):
 return abs(int(hermite_normal_form(mm(a).row_join(mm(b))).det()))==1

def same_group(row,other,n):
 a,b=fmpz_poly(row['a']),fmpz_poly(row['b'])
 c,d=fmpz_poly(other['a']),fmpz_poly(other['b'])
 p=a*d-c*b
 return not (p.truncate(n)-p.right_shift(n))

def row_data(a,b,H,Q):
 n=len(H);cap=n*(Q.bit_length()-1)
 residue=[(x+y)%Q for x,y in zip(a,multiply(b,H))]
 e=valuation(residue,n,cap);d=1 << ((2*e+n-1)//n)
 R=mm(a).row_join(mm(b));RF=fmpz_mat([[int(x) for x in row] for row in R.tolist()])
 A=[[int(x) for x in row] for row in (RF.transpose()*RF).tolist()]
 return dict(a=list(a),b=list(b),valuation=e,d=d,norm=sum(x*x for x in a+b)),A

def discover(H,Q):
 n=len(H);last=n*(Q.bit_length()-1);pi=eye(n)-mm([0,1]+[0]*(n-2));P=eye(n);MH=mm(H)
 rows=[];grams=[];seen=set();groups=[];stats=Counter();incumbent=None;witness=None
 for e in range(last+1):
  if e:P=hermite_normal_form(pi*P)
  basis=P.row_join(-MH).col_join(zeros(n).row_join(eye(n)))
  reduced=fmpz_mat([[int(x) for x in row] for row in basis.T.tolist()]).lll(delta=.99,eta=.51,gram='exact')
  stats['lll_calls']+=1
  assert abs(int(reduced.det()))==1 << e
  for raw in reduced.tolist():
   raw=tuple(int(x) for x in raw);a,b=raw[:n],raw[n:];stats['lll_rows_checked']+=1
   residue=[(x+y)%Q for x,y in zip(a,multiply(b,H))]
   assert valuation(residue,n,last)>=e
   if e==last:
    cost=sum(x*x for x in raw)
    if incumbent is None or cost<incumbent:
     incumbent=cost;witness=(b,tuple(-x for x in a))
   key=canonical(a,b)
   if key in seen:stats['duplicate_orbits']+=1;continue
   seen.add(key);a,b=key[:n],key[n:]
   stats['primitive_tests']+=1
   if not primitive(a,b):stats['nonprimitive_rejects']+=1;continue
   row,A=row_data(a,b,H,Q)
   group=next((j for j,other in enumerate(groups) if same_group(row,other,n)),None)
   if group is None:group=len(groups);groups.append(row)
   row['group']=group;rows.append(row);grams.append(A)
 assert incumbent is not None and sum(x*x for lane in witness for x in lane)==incumbent
 assert all((v-u)%Q==0 for v,u in zip(multiply(H,witness[0]),witness[1]))
 stats['retained_rows']=len(rows);stats['projective_groups']=len(groups)
 return rows,grams,dict(stats),incumbent,witness

def psd(matrix):
 A=[[Fraction(v) for v in row] for row in matrix];d=len(A)
 assert all(A[i][j]==A[j][i] for i in range(d) for j in range(d))
 for k in range(d):
  pivot=A[k][k]
  if pivot<0:return False
  if not pivot:
   if any(A[k][j] for j in range(k+1,d)):return False
   continue
  for i in range(k+1,d):
   for j in range(i,d):
    A[i][j]-=A[i][k]*A[k][j]/pivot;A[j][i]=A[i][j]
  for i in range(k+1,d):A[i][k]=A[k][i]=Fraction(0)
 return True

def verify(H,Q,rows,charges):
 n=len(H);size=2*n;weights=[];group_rows=[];groups=[];grams=[]
 assert len(rows)==len(charges) and all(z>=0 for z in charges)
 for row,z in zip(rows,charges):
  if not z:continue
  assert primitive(row['a'],row['b'])
  actual,A=row_data(row['a'],row['b'],H,Q)
  assert (actual['d'],actual['valuation'])==(row['d'],row['valuation'])
  g=next((j for j,r in enumerate(group_rows) if same_group(row,r,n)),None)
  if g is None:g=len(groups);groups.append(Fraction(0));group_rows.append(row)
  groups[g]+=z;weights.append(z/row['d']);grams.append(A)
 D=lcm(*(c.denominator for c in weights)) if weights else 1
 residual=[[D*int(i==j)-sum(int(D*c)*A[i][j] for c,A in zip(weights,grams)) for j in range(size)] for i in range(size)]
 if not psd(residual):return None
 return sum(groups,Fraction(0))-max(groups,default=Fraction(0))

def trace_ceiling(rows):
 groups={}
 for row in rows:
  b=Fraction(row['norm'],row['d']);g=row['group'];groups[g]=min(groups.get(g,b),b)
 values=sorted(groups.values());total=Fraction(0);upper=Fraction(0)
 for k,v in enumerate(values,1):
  total+=v;upper=max(upper,Fraction(2*(k-1),1)/total)
 return upper

def search(H,Q):
 import cvxpy as cp
 import numpy as np
 started=perf_counter();rows,grams,counts,incumbent,witness=discover(H,Q)
 discovery_time=perf_counter()-started;N=len(rows);dim=2*len(H)
 z=cp.Variable(N,nonneg=True);t=cp.Variable(nonneg=True)
 total=cp.Constant(np.zeros((dim,dim)))
 for i,(row,A) in enumerate(zip(rows,grams)):total=total+z[i]*np.asarray(A,dtype=float)/row['d']
 constraints=[np.eye(dim)-total >> 0]
 for g in range(counts['projective_groups']):constraints.append(cp.sum(z[[i for i,row in enumerate(rows) if row['group']==g]])<=t)
 problem=cp.Problem(cp.Maximize(cp.sum(z)-t),constraints)
 problem.solve(solver='CLARABEL',max_iter=200,tol_gap_abs=1e-8,tol_gap_rel=1e-8,tol_feas=1e-8)
 record=dict(candidate_counts=counts,incumbent=incumbent,witness=witness,rows=rows,
             trace_only_ceiling=str(trace_ceiling(rows)),numerical_status=problem.status,
             numerical_bound=None if problem.value is None else float(problem.value),discovery_seconds=discovery_time,
             attempts=[],status='declined',verified_bound=None)
 if z.value is not None and problem.status in ['optimal','optimal_inaccurate']:
  base=[Fraction(floor(max(0,float(v))*1000000),1000000) for v in z.value]
  for digits in [8,6,4,2]:
   scale=Fraction(10**digits-1,10**digits);charges=[c*scale for c in base]
   bound=verify(H,Q,rows,charges)
   record['attempts'].append(dict(scale=str(scale),exact_psd=bound is not None,bound=None if bound is None else str(bound)))
   if bound is not None:
    record['verified_bound']=str(bound);record['charges']=[str(c) for c in charges]
    record['status']='certified' if bound>incumbent-1 else 'verified_insufficient'
    break
 record['seconds']=perf_counter()-started
 return record
