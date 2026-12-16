"""Price single-tour stock preprocessing and the same exact fplll whole-ball call."""
import gzip,hashlib,json,math,re,resource,subprocess,sys,tempfile,time
from pathlib import Path
D=Path(__file__).resolve().parent
def uts():
 u=resource.getrusage(resource.RUSAGE_CHILDREN)
 return u.ru_utime+u.ru_stime
prefix=Path(subprocess.check_output(['pkg-config','--variable=prefix','fplll'],text=True).strip())
strategy=prefix/'share/fplll/strategies/default.json'
assert strategy.is_file()
previous=0.0
budget=math.floor(120-previous)
def lim():resource.setrlimit(resource.RLIMIT_CPU,(budget,budget+1))
fix=Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'cases.json.gz'
original=json.loads(gzip.decompress(fix.read_bytes()))['61']
rows=original['basis']
wire='['+'\n'.join('['+' '.join(map(str,r))+']' for r in rows)+']\n'
t0=uts();w0=time.monotonic()
args=['fplll','-a','bkz','-b','50','-s',str(strategy),'-bkzmaxloops','1','-of','b']
res=subprocess.run(args,input=wire,capture_output=True,text=True,preexec_fn=lim)
cost=uts()-t0;wall=time.monotonic()-w0
out={'command':args,'preprocessing_cpu':cost,'preprocessing_wall':wall,'bkz_returncode':res.returncode,'bkz_stderr':res.stderr,'budget':120,'prior_cli_default_cpu':previous,'remaining_budget':budget,'exact_inclusive_cap':original['cap'],'input_basis_sha256':hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()}
outp=D/'tuned-full.json'
newrows=[list(map(int,re.findall(r'-?\d+',ln))) for ln in res.stdout.splitlines() if re.search(r'\d',ln)]
if len(newrows)!=60 or not all(len(row)==60 for row in newrows):
 outp.write_text(json.dumps(out,indent=2)+'\n');sys.exit(0)
left=math.floor(budget-cost)
assert left>0
out['minimum_returned_row_q']=min(sum(i*i for i in row) for row in newrows)
out['remaining_enum_process_cpu']=left
outp.write_text(json.dumps(out,indent=2)+'\n')
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp);changed=dict(original,basis=newrows)
 (p/'tuned.gz').write_bytes(gzip.compress(json.dumps({'61':changed}).encode(),mtime=0))
 (p/'external.cpp').write_bytes((D/'external.cpp').read_bytes())
 script=(D/'run_fplll_portable.py').read_text()
 assert script.count('(120,121)')==1
 (p/'run_fplll.py').write_text(script.replace('(120,121)',str((left,left+1))))
 run=subprocess.run([sys.executable,'-B',p/'run_fplll.py',p/'tuned.gz'],capture_output=True,text=True)
 out.update(wrapper_rc=run.returncode,wrapper_stdout=run.stdout,wrapper_stderr=run.stderr)
 if (p/'fplll.json').exists():
  rr=json.loads((p/'fplll.json').read_bytes())
  out['solver']=rr;out['sum_process_cpu']=cost+rr['solver_process_cpu']
  (D/'tuned-full-basis.json.gz').write_bytes(gzip.compress((json.dumps(newrows,separators=(',',':'))+'\n').encode(),mtime=0))
outp.write_text(json.dumps(out,indent=2)+'\n')
print(out.get('solver',{}).get('agrees_with_proved_shell'),out.get('sum_process_cpu'),out.get('wrapper_stderr','')[:200],flush=True)
