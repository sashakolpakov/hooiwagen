"""Verify the completed released closed-ball run and prepare its signed hall observations."""
from pathlib import Path
from hashlib import sha256
from math import factorial, isqrt
import csv
import gzip
import json
import re
import sqlite3
import subprocess
import sys

from flint import fmpz_mat

data = Path(__file__).resolve().parent
base = data.parent
repo = Path(sys.argv[1]).resolve()
subtree = 'code/experiments/coefficient-prime-panels/darmstadt/submissions/'
sys.path.insert(0, str(repo / subtree))
from registry import entry_id, normalize
from verification import vector_text

params = json.loads((data/'inputs.json').read_bytes())
pin = params['registry_commit']
digest = lambda raw: sha256(raw).hexdigest()
def frozen(path, commit=pin):
    return subprocess.check_output(['git', '-C', str(repo), 'show', commit+':'+path])
def db(name):
    conn = sqlite3.connect(':memory:')
    conn.deserialize(frozen(subtree+name+'.sqlite3'))
    return conn
def ints(line):
    return list(map(int, re.findall(r'-?\d+', line)))
def clock(name):
    wall, user, system, rc = (data/(name+'-clock.txt')).read_text().strip().splitlines()[-1].split()
    assert int(rc) in (0,1)
    return {'cpu':float(user)+float(system),'wall':float(wall)}
def json_text(obj):
    return json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n'

n, idx, seed = 56, 87, 107
grade = params['cap']
assert (params['rank'],params['index'],params['seed']) == (n,idx,seed)
old = db('entries')
minima = db('certified-minima')
original = (data/'original.hnf').read_bytes()
h = digest(original)
assert h == params['hnf_sha256']
registered_input=old.execute('select fixture from inputs where hnf_sha=? and rank=? and idx=? and seed=?',(h,n,idx,seed)).fetchone()
assert registered_input is None
assert original==gzip.decompress((base/'fresh-rank56-seeds-104-107/inputs/56-87-107.hnf.gz').read_bytes())
assert gzip.decompress((data/'input.hnf.gz').read_bytes())==original
manifest = (data/'generator-manifest.json').read_bytes()
gen = json.loads((data/'generator-independent.json').read_bytes())
assert gen['manifest_sha256']==digest(manifest) and gen['match']
generator_wire=(data/'generator-check.json').read_bytes()
assert gen['producer_receipt_sha256']==digest(generator_wire)
producer=json.loads(generator_wire)
assert [(x['argv'],x['sha256']) for x in producer['fixtures'] if x['name']==f'{n}-{idx}-{seed}']==[(['--index','87','--seed',str(seed)],h)]
control=old.execute('select hnf_sha,fixture from inputs where rank=? and idx=? and seed=0',(n,idx)).fetchone()
assert control[0]==producer['controls']['87']==digest(gzip.decompress(frozen(subtree+control[1])))
assert [case['hnf_sha'] for case in json.loads(manifest)['cases']
        if (case['rank'],case['index'],case['seed'])==(n,idx,seed)] == [h]
original_lines = original.decode().splitlines()
H = [ints(s) for s in original_lines[:n]]
assert ints(original_lines[n+1]) == [n,idx,seed]
assert all(len(row)==n and row[1:]==[int(i==j) for j in range(1,n)] for i,row in enumerate(H))
p=H[0][0]
root=(-H[1][0])%p
assert all(row[0]==-pow(root,i,p)%p for i,row in enumerate(H[1:],1))
assert sum(c*pow(root,i,p) for i,c in enumerate(ints(original_lines[-1])))%p==0
def hnf_check(w):
    digit,remainder = divmod(w[0]-sum(a*b[0] for a,b in zip(w[1:],H[1:])),p)
    assert remainder == 0 and len(w)==n
    assert [sum(a*b[j] for a,b in zip([digit]+w[1:],H)) for j in range(n)] == w
    return digit
raw_basis=(data/'basis.txt').read_bytes()
prior=base/'fresh-rank56-seeds-104-107/results/56-87-107'
if prior.exists():
    assert raw_basis == (prior/'svp/width-56/terminal.basis').read_bytes()
assert digest(raw_basis)==params['basis_sha256']
paid=(data/'paid-result.json').read_bytes()
assert digest(paid)==params['preparation_receipt']
if prior.exists():
    assert paid==(prior/'result.json').read_bytes()
prec=json.loads(paid)
assert old.execute('select count(*) from benchmark_trials where hnf_sha=?',(h,)).fetchone()[0]==0
assert prior.is_dir()
finite_intake=base/'fresh-rank56-seeds-104-107/intake'
assert gzip.decompress((finite_intake/'evidence'/(digest(paid)+'.gz')).read_bytes())==paid
assert json.loads((data/'finite-witness.jsonl').read_bytes())['source_sha']==digest(paid)
assert prec['halls']['svp']['stages'][-1]['terminal_basis_sha256']==digest(raw_basis)
roster=json.loads(manifest)
for name, expected in roster['sources'].items():
    assert digest(frozen(subtree.removesuffix('submissions/')+name,roster['source_commit']))==expected
assert prec['input_sha256']==h and prec['basis_source']=='cold HNF' and prec['support']==n
svp,approx=prec['organizer_svp_q_max'],prec['organizer_approx_q_max']
assert 0 < grade <= approx and prec['total_cpu']==params['paid_benchmark_cpu']
assert approx**n < n**(2*n)*p**2 <= (approx+1)**n
pi_floor=31415926535897932384626433832795028841971
degree=n//2
scaled=(441*10**40)**degree*factorial(degree)*p
assert (svp*400*(pi_floor+1))**degree < scaled < ((svp+1)*400*pi_floor)**degree
B=[list(map(int,s.split())) for s in raw_basis.decode().splitlines()]
assert len(B)==n
for row in B: hnf_check(row)
M=fmpz_mat(B)
assert abs(M.det())==p
rc=int((data/'terminal.exit').read_text()); assert int((data/'native.exit').read_text())==rc and rc in (0,1)
report=json.loads((data/'worker.json').read_bytes()) if rc==0 else {}
if report: assert report['input_sha256']==h and report['cap']==grade and report['rank']==n
canonical=('['+'\n'.join('['+' '.join(map(str,r))+']' for r in B)+']\n').encode()
if report: assert digest(canonical)==report['basis_sha256']
for name,d in params['public_files'].items():
    fs=(data/name).read_bytes()
    assert digest(fs)==d and fs==frozen(subtree.removesuffix('submissions/')+name,params['public_commit'])
for line in (data/'run-files.sha256').read_text().splitlines():
    d, name=line.split()
    if name!='closed_ball.native':assert digest((data/name).read_bytes())==d
payload=(data/'worker-input.txt').read_bytes()
if report: assert digest(payload)==report['enumerator_input_sha256']
rows=[ints(line) for line in payload.decode().splitlines()]
dim,s,cap,visits=rows[0];w=rows[1];tri=[[0]*j+r for j,r in enumerate(rows[2:])]
assert (dim,cap,visits)==(n,grade,10_000_000_000)
assert all(len(r)==n and r[j]==s for j,r in enumerate(tri)) and min(w)>0 and len(w)==n
A=fmpz_mat(tri)
diff=s*s*M*M.transpose()-A.transpose()*fmpz_mat([[wi*t for t in r] for wi,r in zip(w,tri)])
for k in range(1,n+1):
    assert fmpz_mat([[diff[i,j] for j in range(k)] for i in range(k)]).det()>0
diag=(data/'kernel.stderr').read_text().strip()
coeff=[ints(line) for line in (data/'kernel.stdout').read_text().splitlines()]
if rc==0:
    nodes,leaves=ints(diag)
    assert nodes==report['nodes']<visits and leaves==len(coeff) and [0]*n in coeff
else:
    assert diag=='node budget exhausted' and (data/'worker.json').stat().st_size==0
    nodes=None
words=[]
above_cap_words=[]
rejected={}
for z in coeff:
    assert len(z)==n
    energy=sum(wi*(sum(a*x for a,x in zip(row,z)))**2 for wi,row in zip(w,tri))
    assert energy<=s*s*grade
    if any(z):
        assert next(d for d in reversed(z) if d)>0
        word=[sum(a*r[j] for a,r in zip(z,B)) for j in range(n)]
        q=sum(t*t for t in word)
        if q<=grade:words.extend((word,[-t for t in word]))
        else:
            above_cap_words.extend((word,[-t for t in word]))
            rejected[q]=rejected.get(q,0)+1
words.sort()
assert len(set(map(tuple,words)))==len(words)
all_physical=sorted(words+above_cap_words)
assert len(set(map(tuple,all_physical)))==len(all_physical)
all_digits=[hnf_check(w) for w in all_physical]
digits=[hnf_check(w) for w in words]
norm=lambda w:sum(t*t for t in w)
minimum=min(map(norm,words),default=None)
shell=[w for w in words if norm(w)==minimum]
if rc==0:
    assert report['task']=='complete_closed_ball' and report['squared_minimum']==minimum and report['population']==len(words)
    assert words==json.loads((data/'words.json').read_bytes())
    for subset, key in [(words,'ball_sha256'),(shell,'shell_sha256')]:
        assert digest(json.dumps(subset,separators=(',',':')).encode())==report[key]
finite_record=json.loads((data/'finite-witness.jsonl').read_bytes())
assert finite_record['word'] == prec['halls']['svp']['best_native']['word']
assert finite_record['q']==params['prior_guard_radius'] and finite_record['hnf_sha']==h
prior_guard_wire=(data/'prior-guard-audit.json').read_bytes()
prior_guard=json.loads(prior_guard_wire)
assert digest(prior_guard_wire)==params['prior_guard_audit_sha256']
assert not prior_guard['complete_closed_original_ball'] and prior_guard['native_diagnostic']=='node budget exhausted' and prior_guard['node_allowance']==visits
assert prior_guard['worker_exit']==prior_guard['kernel_exit']==1
assert prior_guard['clocks']['worker']['cpu']==params['prior_guard_worker_cpu']
assert prior_guard['clocks']['worker']['wall']==params['prior_guard_worker_wall']
assert prior_guard['hnf_sha256']==h and prior_guard['basis_sha256']==digest(raw_basis)
assert prior_guard['basis']==B and prior_guard['cap']==params['prior_guard_radius']
assert prior_guard['lower_form_packet'][1:]==rows[1:]
assert prior_guard['lower_form_packet'][0]==[dim,s,params['prior_guard_radius'],visits]
assert [int(x) for x in [prec['organizer_svp_q_max'],prec['organizer_approx_q_max']]]==[svp,approx]
prior_readings=[]
for z in prior_guard['coefficient_rows']:
    if any(z):
        word=[sum(a*r[j] for a,r in zip(z,B)) for j in range(n)]
        prior_readings.extend([word,[-t for t in word]])
assert sorted(prior_readings)==prior_guard['all_signed_physical_leaf_words']
for v in prior_readings:hnf_check(v)
raw_w=(data/'cap-witness.jsonl').read_bytes()
assert digest(raw_w)==params['cap_source_sha256']
cap_records=[json.loads(l) for l in raw_w.splitlines()]
assert len(cap_records)==2
assert sorted(o['word'] for o in cap_records)==sorted(v for v in prior_readings if norm(v)==grade)
for o in cap_records:
    assert o['hnf_sha']==h and o['source_sha']==digest(prior_guard_wire) and o['review_hall']=='SVP'
    assert o['q']==grade<=svp
witness=cap_records[0];assert norm(witness['word'])==grade and witness['word']==[-t for t in cap_records[1]['word']]
if rc==0: assert witness['word'] in words
archived={tuple(finite_record['word'])}|set(map(tuple,prior_readings))
release='bbe816753df0ebda185ae81915704a5f0e612704'
snapshot=sqlite3.connect(':memory:');snapshot.deserialize(frozen(subtree+'entries.sqlite3',release))
for vector_path,vector_sha in snapshot.execute('select vector_file,vector_sha from entries where hnf_sha=?',(h,)):
    raw=frozen(subtree+vector_path,release);assert digest(raw)==vector_sha
    v=ints(raw.decode());hnf_check(v);archived.add(tuple(v))
prior_up_to_sign=archived | {tuple(-t for t in v) for v in archived}
overlap={q:sum(norm(w)==q and tuple(w) in prior_up_to_sign for w in all_physical) for q in sorted({norm(w) for w in all_physical})}
prior_certificate=minima.execute('select minimum_q from minima where hnf_sha=?',(h,)).fetchone()
assert prior_certificate is None
clocks={key:clock(key) for key in ('native','worker','compiler')}
prior={hall:list(snapshot.execute('select q,score from strict_pending where rank=? and hall=?',(n,hall)).fetchone()) for hall in ('SVP','Approx-SVP')}
def route(w):
    return 'SVP' if norm(w)<=int(svp) else 'Approx-SVP'
hall_words=[w for w in all_physical if norm(w)<=int(approx)]
scores={hall:min((norm(w) for w in hall_words if route(w)==hall),default=None) for hall in prior}
display=lambda q:(isqrt(4*q)+1)//2
improves_vs_frozen=[hall for hall,q in scores.items() if q is not None and q<int(prior[hall][0]) and display(q)<prior[hall][1]]
# The finite run supplied the radius. Compare the returned words against the recorded hall selections.
improves = improves_vs_frozen
audit=dict(format='hooiwagen.published-original-closed-ball-replay.v1',rank=n,index=idx,seed=seed,
    hnf_sha256=h,registry_commit=pin,public_commit=params['public_commit'],source_files=params['public_files'],
    cap=grade,paid_preparation_receipt=digest(paid),paid_full_prior_benchmark_cpu=prec['total_cpu'],
    basis_sha256=digest(raw_basis),basis=B,coefficient_rows=coeff,lower_form_packet=rows,
    native_completed_visits=nodes,native_diagnostic=diag,node_allowance=visits,worker_report=report,clocks=clocks,
    worker_exit=rc,kernel_exit=rc,signed_words=words,first_hnf_coefficients=digits,
    all_leading_minors_positive=True,full_integer_basis_verified=True,complete_closed_original_ball=rc==0,
    comparison_release=release,previous_signed_vectors_count=len(archived),prior_pending=prior,prior_minimum_certificate=prior_certificate,organizer_svp_q_max=svp,organizer_approx_q_max=approx,
    squared_minimum=minimum if rc==0 else None,signed_first_shell=shell if rc==0 else None,
    signed_first_shell_count=len(shell) if rc==0 else None,best_returned=scores,improved_slots=improves,improved_vs_frozen_slots=improves_vs_frozen,independent_generator_sha256=digest((data/'generator-independent.json').read_bytes()),
    out_of_cap_raw_grades=rejected,all_signed_physical_leaf_words=all_physical,all_first_hnf_coefficients=all_digits,within_requested_cap_count=len(words),returned_signs_previously_archived_up_to_sign=overlap,preceding_finite_grade=finite_record['q'],prior_guard_cap=prior_guard['cap'],prior_guard_audit_sha256=digest(prior_guard_wire),prior_guard_clocks=prior_guard['clocks'],prior_guard_cap_witness=witness,prior_credit='The preceding 10-billion-node guarded attempt supplied both signs of the smaller radius. The fresh traversal started at the root on the identical full original-lattice basis.')
if rc==0:
    assert report['signed_shortest']==len(shell) and 2<=len(shell)
    assert report['lower_form_leaves_including_zero']==len(coeff)
    assert {int(q):int(c) for q,c in report['grade_counts'].items()}=={q:sum(norm(v)==q for v in words) for q in {norm(v) for v in words}}
    assert len([row for row in coeff if row==[0]*n])==1
    assert len(words)>0 and norm(witness['word'])==grade
source=data/'independent-audit.json';source.write_text(json_text(audit));sd=digest(source.read_bytes())
out=data/'intake';(out/'evidence').mkdir(parents=True,exist_ok=True)
(out/'evidence'/(sd+'.gz')).write_bytes(gzip.compress(source.read_bytes(),mtime=0))
status='complete original closed ball' if rc==0 else 'native node guard'
reason='Released Hooiwagen complete-ball worker on the independently verified full original-HNF frame from the published cold benchmark. The prior guarded traversal supplied the new inclusive radius. This is a fresh traversal on the identical frame. Physical signed returns verified from raw coefficient rows.'
note=f'Previously paid full benchmark took {prec["total_cpu"]:.3f} CPU seconds. The published project worker took {clocks["worker"]["cpu"]:.2f} CPU seconds, {clocks["worker"]["wall"]:.2f} elapsed; compilation recorded separately. {status}. Prior guarded worker at {prior_guard["cap"]:,} used {prior_guard["clocks"]["worker"]["cpu"]:.2f} CPU seconds and supplied the new inclusive radius {grade:,}.'
if rc==0 and minimum>svp:
    note+=f' The full-input squared minimum is {minimum:,}, above the organizer SVP cutoff of {svp:,} on this input. Its shortest vectors qualify in the Approx-SVP band.'
docs=[];tsv=[]
for word in hall_words:
    q=norm(word);hall=route(word)
    doc=dict(index=idx,seed=seed,hnf=str((data/'original.hnf').resolve()),hnf_sha=h,source=str(source),source_sha=sd,q=q,word=word,review_hall=hall,disposition='candidate' if hall in improves and q==scores[hall] else 'research',source_group='project',ideal_use='yes',attribution='Hooiwagen',link='https://github.com/sashakolpakov/hooiwagen',method='Published Hooiwagen original-HNF preparation and closed-ball readout.',note=note+' This signed physical readback comes from a preserved lower-form leaf above the requested cap.' if q>grade else note,form_note=note+' This signed physical readback comes from a preserved lower-form leaf above the requested cap.' if q>grade else note)
    item,_,_=normalize(doc,out,{}, {},{},repo/subtree,{})
    assert item['id']==entry_id(h,digest(vector_text(word).encode()))
    docs.append(doc);tsv.append('\t'.join((item['id'],sd,'hooiwagen_only',reason,sd)))
(out/'acquisition-reviews.tsv').write_text(''.join(row+'\n' for row in sorted(tsv)))
(out/'registry.jsonl').write_text(''.join(map(json_text,docs)))
with (out/'trials.csv').open('w',newline='') as fh:
    csv.writer(fh,lineterminator='\n').writerow(['56-87-107','hooiwagen-stock-free/published-known-basis-closed-ball-10b-56-87-107-cap4036932',status+f', {len(words)} nonzero signed through requested cap, {len(hall_words)} eligible signed raw physical readbacks',len(hall_words),round(clocks['worker']['cpu'],2),'Ubuntu complete-ball worker, including native kernel. Previous 0.532100 CPU acquisition and 414.16 CPU guarded worker are charged separately; compilation and input generation separate.',clocks['worker']['wall'],scores['SVP'] or '',scores['Approx-SVP'] or '',h,'../../evidence/'+sd+'.gz',sd])
(out/'evidence'/(digest(prior_guard_wire)+'.gz')).write_bytes(gzip.compress(prior_guard_wire,mtime=0))
(out/'SHA256SUMS').write_text(''.join(digest(f.read_bytes())+'  '+str(f.relative_to(out))+'\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='SHA256SUMS'))
print('Receipt',sd,'manifest',digest((out/'registry.jsonl').read_bytes()),'returned',scores,'nodes',nodes,'words',len(words),'min',audit['squared_minimum'],'improves',improves,'clocks',clocks)
