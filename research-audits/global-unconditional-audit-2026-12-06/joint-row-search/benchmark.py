import hashlib,json,subprocess,sys
from pathlib import Path
from time import perf_counter
from fractions import Fraction
from search import search
HERE=Path(__file__).resolve().parent

def fixtures():
 old={c['name']:c for c in json.loads((HERE.parent/'global_graph_fixtures.json').read_text())}
 out=[dict(name='identity-n4-q16',n=4,Q=16,H=[1,0,0,0])]
 for name in ['dense-n8-q16','dense-n16-q4']:
  c=old[name];out.append(dict(name=name,n=len(c['H'][0][0]),Q=c['Q'],H=c['H'][0][0]))
 return out

def worker(case):
 Q=case['Q'];H=[(v+Q//2)%Q-Q//2 for v in case['H']]
 r=search(H,Q)
 if case['name']=='identity-n4-q16':
  assert r['incumbent']>=2 and (r['verified_bound'] is None or Fraction(r['verified_bound'])<=2)
 if case['name']=='dense-n8-q16':
  assert r['incumbent']>=27 and (r['verified_bound'] is None or Fraction(r['verified_bound'])<=27)
 r['public_H_centered']=H
 print(json.dumps(r))

def main():
 cases=fixtures();(HERE/'fixtures.json').write_text(json.dumps(cases,indent=2)+'\n')
 freeze={f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in ['PROTOCOL.md','search.py','benchmark.py','fixtures.json']}
 (HERE/'freeze.json').write_text(json.dumps(freeze,indent=2)+'\n')
 out={'source_sha256':freeze,'cases':[]}
 for i,c in enumerate(cases):
  start=perf_counter()
  try:
   p=subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'worker',str(i)],text=True,capture_output=True,timeout=90)
   r=json.loads(p.stdout) if p.returncode==0 else dict(status='error',stderr=p.stderr,stdout=p.stdout)
   if p.returncode==0 and p.stderr:r['numerical_warnings']=p.stderr
  except subprocess.TimeoutExpired:r=dict(status='timeout',wall_cap_seconds=90)
  r.update(name=c['name'],process_seconds=perf_counter()-start);out['cases'].append(r)
  (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
  print(c['name'],r['status'],r.get('verified_bound'),r.get('candidate_counts'),round(r['process_seconds'],3),flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:worker(fixtures()[int(sys.argv[2])])
 else:main()
