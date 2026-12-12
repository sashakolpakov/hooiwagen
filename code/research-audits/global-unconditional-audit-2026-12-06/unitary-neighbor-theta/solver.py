"""Exact truncated theta of the supplied split-prime unitary neighbor P/Pbar."""
from collections import Counter
from math import isqrt
from time import perf_counter

def evaluate(a,r,modulus):
 value=0
 for x in reversed(a):value=(value*r+x)%modulus
 return value

def prepare(n,p,r):
 assert n>=2 and n&(n-1)==0 and p>2 and (p-1)%(2*n)==0
 assert all(p%d for d in range(2,isqrt(p)+1))
 assert 0<r<p and pow(r,n,p)==p-1
 roots=[pow(r,2*j+1,p) for j in range(n)]
 assert len(set(roots))==n
 digit=-((r**n+1)//p)*pow(n*pow(r,n-1,p)%p,-1,p)%p
 lifted=r+p*digit;assert pow(lifted,n,p*p)==p*p-1
 powers=[pow(r,j,p) for j in range(n)];invn=pow(n,-1,p)
 v=[invn*z%p for z in powers]
 return dict(n=n,p=p,r=r,roots=roots,lifted=lifted,powers=powers,v=v,invn=invn)

def centered(t,data):
 p=data['p'];return [(t*v+p//2)%p-p//2 for v in data['v']]

def member(numerator,data):
 p=data['p'];bar=pow(data['r'],-1,p)
 return (all(evaluate(numerator,s,p)==0 for s in data['roots'] if s!=bar)
         and evaluate(numerator,data['lifted'],p*p)==0)

def preflight(data):
 """Check constant and all linear coefficients of the membership identity."""
 p=data['p'];n=data['n'];counts=Counter();bar=pow(data['r'],-1,p)
 for t in range(1,p):
  a=centered(t,data);squares=sum(x*x for x in a)
  assert squares%p==0
  for s in data['roots']:
   if s!=bar:assert evaluate(a,s,p)==0;counts['split_root_checks']+=1
  evaluation=evaluate(a,data['lifted'],p*p);assert evaluation%p==0
  factor=2*t*data['invn']%p;assert factor
  assert (squares//p-factor*(evaluation//p))%p==0
  counts['constant_checks']+=1
  for a_j,r_j in zip(a,data['powers']):
   assert (2*a_j-factor*r_j)%p==0;counts['linear_coefficient_checks']+=1
 return dict(counts)

def residue_orbits(data):
 n=data['n'];p=data['p'];step=pow(data['r'],-1,p)
 seen=bytearray(p);out=[]
 for first in range(1,p):
  if seen[first]:continue
  orbit=[];t=first
  for _ in range(2*n):
   assert t and not seen[t];seen[t]=1;orbit.append(t);t=t*step%p
  assert t==first and first==min(orbit);out.append(orbit)
 assert sum(seen)==p-1 and len(out)*2*n==p-1
 return out

def traceback(history,state):
 word=[]
 for parent in reversed(history):
  state,u=parent[state];word.append(u)
 return list(reversed(word))

def zero_coset(data,B):
 p=data['p'];counts={(0,0):1};history=[];stats=Counter()
 options=[(u,u*u) for u in range(-isqrt(B),isqrt(B)+1)]
 for r_j in data['powers']:
  following={};parent={};stats['states_processed']+=len(counts);stats['coordinate_options']+=len(options)
  for (energy,syndrome),ways in counts.items():
   for u,cost in options:
    stats['transition_attempts']+=1
    if energy+cost>B:stats['cap_rejections']+=1;continue
    key=(energy+cost,(syndrome+u*r_j)%p)
    if key not in following:following[key]=0;parent[key]=((energy,syndrome),u)
    following[key]+=ways;stats['accepted_updates']+=1
  counts=following;history.append(parent)
  stats['states_created']+=len(counts);stats['peak_states']=max(stats['peak_states'],len(counts))
 theta=[counts.get((e,0),0) for e in range(B+1)]
 minimum=next((e for e in range(1,B+1) if theta[e]),None)
 witness=None if minimum is None else [p*u for u in traceback(history,(minimum,0))]
 stats['stored_predecessors']=sum(len(h) for h in history)
 stats['count_bits']=max(v.bit_length() for v in counts.values())
 return theta,minimum,witness,dict(stats)

def fractional_coset(data,t,B):
 p=data['p'];a=centered(t,data);squares=sum(x*x for x in a)
 assert squares%p==0
 k0=squares//p;cap=p*B-k0;stats=Counter();theta=[0]*(B+1)
 if cap<0:return theta,None,None,dict(t=t,baseline_scaled=k0,cap=cap,skipped=True,counts={})
 counts={0:1};history=[]
 for a_j in a:
  radius=isqrt(p*cap+a_j*a_j)
  lo=-((radius+a_j)//p);hi=(radius-a_j)//p
  options=[(u,p*u*u+2*a_j*u) for u in range(lo,hi+1)]
  assert all(0<=cost<=cap for u,cost in options)
  assert (0,0) in options
  following={};parent={};stats['states_processed']+=len(counts);stats['coordinate_options']+=len(options)
  for previous,ways in counts.items():
   for u,cost in options:
    stats['transition_attempts']+=1;key=previous+cost
    if key>cap:stats['cap_rejections']+=1;continue
    if key not in following:following[key]=0;parent[key]=(previous,u)
    following[key]+=ways;stats['accepted_updates']+=1
  counts=following;history.append(parent)
  stats['states_created']+=len(counts);stats['peak_states']=max(stats['peak_states'],len(counts))
 for cost,ways in counts.items():
  if (k0+cost)%p==0:theta[(k0+cost)//p]+=ways
 assert theta[0]==0
 minimum=next((e for e in range(1,B+1) if theta[e]),None)
 witness=None
 if minimum is not None:
  u=traceback(history,p*minimum-k0);witness=[a_j+p*u_j for a_j,u_j in zip(a,u)]
 stats['stored_predecessors']=sum(len(h) for h in history)
 stats['count_bits']=max(v.bit_length() for v in counts.values())
 return theta,minimum,witness,dict(t=t,baseline_scaled=k0,cap=cap,skipped=False,counts=dict(stats))

def theta(n,p,r,B):
 started=perf_counter();assert isinstance(B,int) and B>=0
 data=prepare(n,p,r);identity=preflight(data);orbits=residue_orbits(data)
 coefficients,minimum,witness,zero_counts=zero_coset(data,B)
 zero_theta=list(coefficients);records=[];witness_t=0 if witness is not None else None
 for orbit in orbits:
  counts,candidate,word,record=fractional_coset(data,orbit[0],B)
  record.update(orbit=orbit,theta_per_coset=counts);records.append(record)
  coefficients=[a+len(orbit)*b for a,b in zip(coefficients,counts)]
  if candidate is not None and (minimum is None or candidate<minimum):minimum,witness,witness_t=candidate,word,orbit[0]
 assert coefficients[0]==1
 if witness is not None:
  assert any(witness) and sum(x*x for x in witness)==p*p*minimum and member(witness,data)
  assert minimum==next(e for e in range(1,B+1) if coefficients[e])
 return dict(status='complete',n=n,p=p,r=r,B=B,theta=coefficients,minimum=minimum,
             minimum_certified=minimum is not None,witness=None if witness is None else dict(numerator=witness,denominator=p,coset=witness_t),
             preflight=identity,primality_trial_divisors=max(0,isqrt(p)-1),
             orbit_residues_processed=p-1,orbit_count=len(orbits),zero_coset_theta=zero_theta,
             zero_coset_counts=zero_counts,nonzero_cosets=records,seconds=perf_counter()-started)
