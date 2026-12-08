"""Independent saved-output review; only small traceback DPs are replayed."""
from pathlib import Path
from math import isqrt
import hashlib,json
HERE=Path(__file__).resolve().parent;PEER=HERE.parent/'unitary-neighbor-dp'
path=PEER/'results.json';data=json.loads(path.read_text())
frozen=json.loads((HERE/'results.json').read_text())['cases'][-1]
n,p,r,B=(data[k] for k in ['n','p','r','cap'])
assert (n,p,r,B)==(32,193,94,32)
assert data['theta_coefficients'][:5]==frozen['theta']
assert data['native_coefficients'][:5]==frozen['zero_coset_theta']
reference={c['t']:c for c in frozen['nonzero_cosets']}
for c in data['nonzero_cosets']:assert c['coefficients'][:5]==reference[c['t']]['theta_per_coset']

def convolution(a,b):
 return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(B+1)]

def power(a,k):
 out=[1]+[0]*B
 for _ in range(k):out=convolution(out,a)
 return out

theta3=[0]*(B+1);theta4=[0]*(B+1);S=[0]*(B+1)
theta3[0]=theta4[0]=1
for k in range(1,isqrt(B)+1):theta3[k*k]=2;theta4[k*k]=2*(-1)**k
for k in range(B+1):
 if k*(k+1)<=B:S[k*(k+1)]=1
# theta2=2*q^(1/4)*S, so Delta8=theta2^4*theta4^4/16=q*S^4*theta4^4.
raw=convolution(power(S,4),power(theta4,4));delta=[0]+raw[:B]
basis=[convolution(power(theta3,n-8*j),power(delta,j)) for j in range(n//8+1)]
coordinates=[];reconstructed=[0]*(B+1)
for j,column in enumerate(basis):
 assert column[j]==1 and not any(column[:j])
 coefficient=frozen['theta'][j]-reconstructed[j];coordinates.append(coefficient)
 reconstructed=[a+coefficient*b for a,b in zip(reconstructed,column)]
assert coordinates==data['modular_coordinates']==[1,-64,576,0,0]
assert reconstructed==data['theta_coefficients']

rho=next(r+p*k for k in range(p) if pow(r+p*k,n,p*p)==p*p-1)
assert rho==data['rho']
roots=[s for s in range(p) if pow(s,n,p)==p-1];bar=pow(r,-1,p)
def evaluate(word,s,modulus):return sum(x*pow(s,j,modulus) for j,x in enumerate(word))%modulus
def check_witness(word,energy,t):
 assert len(word)==n and any(word) and sum(x*x for x in word)==energy*p*p
 assert evaluate(word,rho,p*p)==0
 assert all(evaluate(word,s,p)==0 for s in roots if s!=bar)
 assert all((x-t*pow(n,-1,p)*pow(r,j,p))%p==0 for j,x in enumerate(word))
 return dict(coset=t,energy=energy,integral=all(x%p==0 for x in word),direct_p2_membership=True)
witnesses=[check_witness(data['witness_numerator'],data['minimum'],0)]
for c in data['nonzero_cosets']:witnesses.append(check_witness(c['first_witness_numerator'],c['first_energy'],c['t']))
aggregate=list(data['native_coefficients'])
for c in data['nonzero_cosets']:aggregate=[a+2*n*b for a,b in zip(aggregate,c['coefficients'])]
assert aggregate==data['theta_coefficients'] and aggregate[0]==1

def choices_and_cap(t,cap):
 a=[(t*pow(n,-1,p)*pow(r,j,p)+p//2)%p-p//2 for j in range(n)]
 assert sum(x*x for x in a)%p==0
 baseline=sum(x*x for x in a)//p;limit=p*cap-baseline;all_options=[]
 for x in a:
  radius=isqrt(p*limit+x*x)
  options=[(u,p*u*u+2*x*u) for u in range(-((radius+x)//p),(radius-x)//p+1)]
  radius2=isqrt(limit//p)+2
  proposed=[(u,p*u*u+2*x*u) for u in range(-radius2,radius2+1) if 0<=p*u*u+2*x*u<=limit]
  assert options==proposed;all_options.append(options)
 return all_options,baseline,limit

def coset_scans(t,cap):
 options,baseline,limit=choices_and_cap(t,cap)
 return sum(limit-cost+1 for row in options for u,cost in row)

def replay_coset_trace(c):
 cap=c['first_energy'];options,baseline,limit=choices_and_cap(c['t'],cap)
 dp={0:1};positive=0
 for row in options:
  following={}
  for old,count in dp.items():
   for u,cost in row:
    if old+cost<=limit:following[old+cost]=following.get(old+cost,0)+count;positive+=1
  dp=following
 coefficients=[dp.get(p*e-baseline,0) for e in range(cap+1)]
 assert coefficients==c['coefficients'][:cap+1]
 return dict(kind='fractional traceback rerun',coset=c['t'],cap=cap,
             scanned_transitions=coset_scans(c['t'],cap),positive_transitions=positive)

def native_scans(cap):return n*p*sum(cap-u*u+1 for u in range(-isqrt(cap),isqrt(cap)+1))

def replay_native_trace(cap):
 dp={(0,0):1};positive=0
 for j in range(n):
  following={};weight=pow(r,j,p)
  for (e,s),count in dp.items():
   for u in range(-isqrt(cap),isqrt(cap)+1):
    if e+u*u<=cap:
     key=(e+u*u,(s+u*weight)%p);following[key]=following.get(key,0)+count;positive+=1
  dp=following
 assert [dp.get((e,0),0) for e in range(cap+1)]==data['native_coefficients'][:cap+1]
 return dict(kind='native traceback rerun',cap=cap,scanned_transitions=native_scans(cap),positive_transitions=positive)

assert native_scans(B)==data['native_scanned_transitions']
for c in data['nonzero_cosets']:assert coset_scans(c['t'],B)==c['scanned_transitions']
extra=[replay_coset_trace(c) for c in data['nonzero_cosets']]+[replay_native_trace(data['minimum'])]
main_scans=data['native_scanned_transitions']+sum(c['scanned_transitions'] for c in data['nonzero_cosets'])
main_positive=data['native_positive_transitions']+sum(c['positive_transitions'] for c in data['nonzero_cosets'])
out=dict(status='PASS',comparison_scope='Subsequent exploratory B32 extension, distinct from frozen B4.',
         first_five_coefficients=frozen['theta'],modular_coordinates=coordinates,
         independent_delta_definition='theta2^4 theta4^4/16, with q^(squared energy)',
         all_coefficients_through_32_match=True,witness_checks=witnesses,
         reported_main_dp_scans=main_scans,reported_main_positive_transitions=main_positive,
         unreported_traceback_reruns=extra,
         total_dp_scans_including_reruns=main_scans+sum(x['scanned_transitions'] for x in extra),
         total_positive_transitions_including_reruns=main_positive+sum(x['positive_transitions'] for x in extra),
         performance_run_repeated=False,only_small_traceback_dps_replayed=True,
         source_sha256={str(f.relative_to(HERE.parent)):hashlib.sha256(f.read_bytes()).hexdigest() for f in [path,PEER/'check.py',PEER/'README.md',HERE/'results.json']},
         checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(HERE/'peer_extension_review_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['source_sha256','checker_sha256']},indent=2))
