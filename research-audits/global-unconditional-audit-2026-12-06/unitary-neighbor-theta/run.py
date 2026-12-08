"""Freeze then run the fixed panel, retaining all failed cases."""
from pathlib import Path
from time import perf_counter
import hashlib,json,subprocess,sys
from solver import theta
from check_controls import verify_control
HERE=Path(__file__).resolve().parent
CASES=[dict(name=f'n{n}-p{p}',n=n,p=p,r=r,B=B,control=control)
       for n,p,r,B,control in [(2,5,2,2,True),(2,13,5,2,True),(2,17,4,2,True),
                             (4,17,2,2,True),(4,41,3,2,True),(32,193,94,4,False)]]

def worker(index):
 case=CASES[index];result=theta(*(case[k] for k in ['n','p','r','B']))
 if case['control']:result['independent_control']=verify_control(case,result)
 print(json.dumps(result))

def main():
 (HERE/'fixtures.json').write_text(json.dumps(CASES,indent=2)+'\n')
 sources=['PROTOCOL.md','solver.py','check_controls.py','run.py','fixtures.json']
 freeze={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in sources}
 (HERE/'freeze.json').write_text(json.dumps(freeze,indent=2)+'\n')
 output=dict(source_sha256=freeze,cases=[])
 for index,case in enumerate(CASES):
  start=perf_counter()
  try:
   process=subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'worker',str(index)],capture_output=True,text=True,timeout=30)
   result=json.loads(process.stdout) if process.returncode==0 else dict(status='error',stdout=process.stdout,stderr=process.stderr)
  except subprocess.TimeoutExpired:result=dict(status='timeout',process_cap_seconds=30)
  result.update(name=case['name'],process_seconds=perf_counter()-start);output['cases'].append(result)
  (HERE/'results.json').write_text(json.dumps(output,indent=2)+'\n')
  print(case['name'],result['status'],result.get('theta'),round(result['process_seconds'],4),flush=True)

if __name__=='__main__':
 if len(sys.argv)>1:worker(int(sys.argv[2]))
 else:main()
