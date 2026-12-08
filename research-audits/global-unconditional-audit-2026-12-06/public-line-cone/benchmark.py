import hashlib,importlib.util,json,subprocess,sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter
from sympy import eye
from sympy.matrices.normalforms import hermite_normal_form
from solver import solve_public
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def source():
 n,p,w=32,193,94
 center=lambda z:(z+p//2)%p-p//2
 c=[center(pow(n,-1,p)*pow(w,-j,p)) for j in range(n)]
 B=eye(n);B[0,0]=p
 for j in range(1,n):B[0,j]=-center(pow(w,j,p))
 return n,p,c,B

def fixtures():
 n,p,c,B=source()
 cap=min(sum(int(B[i,j])**2 for i in range(n)) for j in range(n))
 C=2*n;lower=16*C*(cap+2);a=1 << (lower-1).bit_length();T=(1+a*a)*(cap+1)
 Q=1 << max(4*T**n,p*(1+a+C)*(1+a)*(cap+1)).bit_length()
 H=[]
 for j,v in enumerate(c):
  residue=int(j==0)+2*int(j==1)
  z=(Fraction(Q*v,p)-residue)/4+Fraction(1,2)
  H.append((residue+4*(z.numerator//z.denominator)+a*int(j==0))%Q)
 assert H[0]%4==1 and H[1]%4==2 and all(v%4==0 for v in H[2:])
 out=[dict(name='nonprincipal-prescribed-prefix',n=n,Q=Q,H=H)]
 Q=2**100;assert (Q-16)%p==0
 out.append(dict(name='nonprincipal-known-rational-line',n=n,Q=Q,H=[(int(j==0)+(Q-16)*v//p)%Q for j,v in enumerate(c)]))
 names=['dense-n8-q16','dense-n16-q4','dense-n16-q8','dense-n16-q16','half-prefix-n16-q16']
 old={c['name']:c for c in json.loads((HERE.parent/'global_graph_fixtures.json').read_text())}
 for name in names:
  case=old[name];h=case['H'][0][0]
  out.append(dict(name=name,n=len(h),Q=case['Q'],H=h))
 return out

def worker(case):
 n,Q,H=case['n'],case['Q'],case['H']
 report,line,witness=solve_public(n,Q,H)
 if case['name'].startswith('nonprincipal'):
  _,_,_,expected=source()
  report['recovered_source_ideal_equal']=hermite_normal_form(line['B'])==hermite_normal_form(expected)
  assert report['recovered_source_ideal_equal']
  if witness:
   report['first_track_coefficient_energy']=sum(v*v for v in witness[0])
   if report['status']=='global_certified':assert report['first_track_coefficient_energy']==3
  if case['name']=='nonprincipal-known-rational-line' and report['status']=='global_certified':
   assert report['minimum']==1286 and report['inner_shell_size']==64
  if case['name']=='nonprincipal-prescribed-prefix':
   path=ROOT/'research-audits/dyadic-single-row/companion-search/check.py'
   spec=importlib.util.spec_from_file_location('companion_public',path)
   module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
   companion,_=module.recover(n,Q,module.fmpz_poly(H))
   report['companion_public_row_comparison']=companion
   assert companion['status']!='certified'
 print(json.dumps(report))

def main():
 cases=fixtures();(HERE/'fixtures.json').write_text(json.dumps(cases,indent=2)+'\n')
 sources=[HERE/f for f in ['PROTOCOL.md','solver.py','benchmark.py','fixtures.json']]+[HERE.parent/'global-orbit-cone'/f for f in ['orbit_cone.py','orbit_cone_v2.py']]
 freeze={str(f.relative_to(HERE.parent)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sources}
 (HERE/'freeze.json').write_text(json.dumps(freeze,indent=2)+'\n')
 out={'source_sha256':freeze,'cases':[]}
 for i,case in enumerate(cases):
  start=perf_counter()
  try:
   p=subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'worker',str(i)],capture_output=True,text=True,timeout=25)
   r=json.loads(p.stdout) if p.returncode==0 else dict(status='error',stdout=p.stdout,stderr=p.stderr)
  except subprocess.TimeoutExpired:r=dict(status='timeout',wall_cap_seconds=25)
  r.update(name=case['name'],process_seconds=perf_counter()-start);out['cases'].append(r)
  (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
  print(case['name'],r['status'],r.get('minimum'),round(r['process_seconds'],3),flush=True)

if __name__=='__main__':
 if len(sys.argv)>1:worker(fixtures()[int(sys.argv[2])])
 else:main()
