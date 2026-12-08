"""Optimistic finite-portfolio trace assessment, no image-SVP calls."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from time import perf_counter
import hashlib,json,subprocess,sys
from flint import fmpz_mat
from sympy import eye,zeros
from sympy.matrices.normalforms import hermite_normal_form
from search import mm,multiply,canonical,valuation,same_group,trace_ceiling
HERE=Path(__file__).resolve().parent

def assess(case):
 start=perf_counter();Q=case['Q'];H=[(x+Q//2)%Q-Q//2 for x in case['H']];n=len(H);cap=n*(Q.bit_length()-1)
 pi=eye(n)-mm([0,1]+[0]*(n-2));P=eye(n);MH=mm(H)
 seen=set();groups=[];rows=[];images=[];image_cache={};stats=Counter();incumbent=None;witness=None
 for e in range(cap+1):
  if e:P=hermite_normal_form(pi*P)
  basis=P.row_join(-MH).col_join(zeros(n).row_join(eye(n)))
  reduced=fmpz_mat([[int(v) for v in row] for row in basis.T.tolist()]).lll(delta=.99,eta=.51,gram='exact')
  stats['row_lll_calls']+=1;assert abs(int(reduced.det()))==1<<e
  for raw in reduced.tolist():
   raw=tuple(int(v) for v in raw);a,b=raw[:n],raw[n:];stats['basis_rows_checked']+=1
   residue=[u+v for u,v in zip(a,multiply(b,H))]
   assert valuation(residue,n,cap)>=e
   if e==cap:
    cost=sum(v*v for v in raw)
    if incumbent is None or cost<incumbent:incumbent=cost;witness=(b,tuple(-v for v in a))
   key=canonical(a,b)
   if key in seen:stats['duplicate_row_orbits']+=1;continue
   seen.add(key);a,b=key[:n],key[n:]
   generators=mm([u+v for u,v in zip(a,multiply(b,H))]).row_join(Q*mm(b))
   C=hermite_normal_form(generators);stats['image_hnf_calls']+=1
   assert C.shape==(n,n) and C.det()!=0
   inclusion=C.inv()*generators;assert all(v.q==1 for v in inclusion)
   image_key=tuple(int(v) for v in C)
   image_id=image_cache.get(image_key)
   if image_id is None:
    image_id=len(images);image_cache[image_key]=image_id
    L=fmpz_mat([[int(v) for v in row] for row in C.T.tolist()]).lll(delta=.99,eta=.51,gram='exact')
    stats['image_lll_calls']+=1
    assert abs(int(L.det()))==abs(int(C.det()))
    upper=min(sum(int(v)**2 for v in row) for row in L.tolist())
    images.append(dict(basis=[[int(v) for v in row] for row in C.tolist()],upper=upper,index=abs(int(C.det()))))
   else:stats['duplicate_images']+=1
   row=dict(a=list(a),b=list(b),norm=sum(v*v for v in a+b),image=image_id,d=images[image_id]['upper'])
   group=next((g for g,r in enumerate(groups) if same_group(row,r,n)),None)
   if group is None:group=len(groups);groups.append(row)
   row['group']=group;rows.append(row)
 stats['retained_rows']=len(rows);stats['projective_groups']=len(groups);stats['distinct_images']=len(images)
 upper=trace_ceiling(rows)
 return dict(name=case['name'],H=H,Q=Q,counts=dict(stats),incumbent=incumbent,witness=witness,
             optimistic_trace_ceiling=str(upper),can_reach_incumbent_threshold=upper>incumbent-1,
             rows=rows,images=images,status='complete',seconds=perf_counter()-start)

def main():
 cases=json.loads((HERE/'fixtures.json').read_text())[:2]
 freeze={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in ['NONPRIMITIVE_ASSESSMENT_PROTOCOL.md','assess_nonprimitive.py','search.py','fixtures.json']}
 (HERE/'nonprimitive_assessment_freeze.json').write_text(json.dumps(freeze,indent=2)+'\n')
 out=dict(source_sha256=freeze,cases=[])
 for i,c in enumerate(cases):
  start=perf_counter()
  try:
   p=subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'worker',str(i)],capture_output=True,text=True,timeout=90)
   r=json.loads(p.stdout) if p.returncode==0 else dict(name=c['name'],status='error',stderr=p.stderr,stdout=p.stdout)
  except subprocess.TimeoutExpired:r=dict(name=c['name'],status='timeout',wall_cap_seconds=90)
  r['process_seconds']=perf_counter()-start;out['cases'].append(r)
  (HERE/'nonprimitive_assessment_results.json').write_text(json.dumps(out,indent=2)+'\n')
  print(c['name'],r['status'],r.get('optimistic_trace_ceiling'),r.get('counts'),flush=True)

if __name__=='__main__':
 if len(sys.argv)>1:print(json.dumps(assess(json.loads((HERE/'fixtures.json').read_text())[int(sys.argv[2])])))
 else:main()
