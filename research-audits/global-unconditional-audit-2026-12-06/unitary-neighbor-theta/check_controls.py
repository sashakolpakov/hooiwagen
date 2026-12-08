"""Independent tiny physical enumeration using only direct ideal membership."""
from math import isqrt

def verify_control(case,result):
 n,p,r,B=(case[k] for k in ['n','p','r','B'])
 assert n<=4 and B<=2
 lifted=next(r+p*j for j in range(p) if pow(r+p*j,n,p*p)==p*p-1)
 roots=[s for s in range(p) if pow(s,n,p)==p-1];bar=pow(r,-1,p)
 def evaluate(a,s,modulus):return sum(v*pow(s,j,modulus) for j,v in enumerate(a))%modulus
 def member(a):
  return all(evaluate(a,s,p)==0 for s in roots if s!=bar) and evaluate(a,lifted,p*p)==0
 bound=B*p*p;counts=[0]*(B+1);nodes=leaves=rejections=0;word=[]
 def visit(residues,remaining):
  nonlocal nodes,leaves,rejections
  nodes+=1
  if len(word)==n:
   leaves+=1
   if not member(word):rejections+=1;return
   energy=bound-remaining;assert energy%(p*p)==0
   counts[energy//(p*p)]+=1;return
  a=residues[len(word)];radius=isqrt(remaining)
  for u in range(-((radius+a)//p),(radius-a)//p+1):
   z=a+p*u;word.append(z);visit(residues,remaining-z*z);word.pop()
 invn=pow(n,-1,p)
 for t in range(p):visit([t*invn*pow(r,j,p)%p for j in range(n)],bound)
 assert counts==result['theta']
 minimum=next((e for e in range(1,B+1) if counts[e]),None)
 assert minimum==result['minimum']
 witness=result['witness']
 if witness is not None:
  assert witness['denominator']==p and member(witness['numerator'])
  assert sum(v*v for v in witness['numerator'])==minimum*p*p
 return dict(status='PASS',theta=counts,minimum=minimum,physical_nodes=nodes,
             physical_leaf_words=leaves,membership_rejections=rejections,all_residue_cosets=p)
