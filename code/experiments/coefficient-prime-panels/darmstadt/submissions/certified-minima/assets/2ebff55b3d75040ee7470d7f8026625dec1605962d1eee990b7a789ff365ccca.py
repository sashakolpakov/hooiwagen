"""Verify the released worker on the original public input, reprice its signed leaves and archive the timing."""
from pathlib import Path
from hashlib import sha256
from math import isqrt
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

n, idx, seed = 56, 87, 0
grade = params['cap']
assert (params['rank'],params['index'],params['seed']) == (n,idx,seed)
old = db('entries')
minima = db('certified-minima')
original = (data/'original.hnf').read_bytes()
h = digest(original)
assert h == params['hnf_sha256']
hnf_name, svp, approx = old.execute('select fixture,svp_q_max,approx_q_max from inputs join hall_cutoffs using(hnf_sha) where hnf_sha=? and idx=? and rank=? and seed=?',(h,idx,n,seed)).fetchone()
assert gzip.decompress(frozen(subtree+hnf_name))==original and grade<=int(svp)<=int(approx)
original_lines = original.decode().splitlines()
H = [ints(s) for s in original_lines[:n]]
assert ints(original_lines[n+1]) == [n,idx,seed]
assert all(len(row)==n and row[1:]==[int(i==j) for j in range(1,n)] for i,row in enumerate(H))
p=H[0][0]
root=(-H[1][0])%p
assert all(row[0]==(-pow(root,i,p))%p for i,row in enumerate(H[1:],1))
assert sum(v*pow(root,i,p) for i,v in enumerate(ints(original_lines[-1])))%p==0
def hnf_check(w):
    digit,remainder = divmod(w[0]-sum(a*b[0] for a,b in zip(w[1:],H[1:])),p)
    assert remainder == 0 and len(w)==n
    assert [sum(a*b[j] for a,b in zip([digit]+w[1:],H)) for j in range(n)] == w
    return digit
raw_basis=(data/'basis.txt').read_bytes()
prior=base/'posted-inputs/results/56-87-0'
if prior.is_dir(): assert raw_basis == (prior/'svp/width-56/terminal.basis').read_bytes()
assert digest(raw_basis)==params['basis_sha256']
paid=(data/'paid-result.json').read_bytes()
if prior.exists(): assert paid==(prior/'result.json').read_bytes()
assert digest(paid)==params['preparation_receipt']
assert (old.execute('select count(*) from benchmark_trials where timing_sha=?',(digest(paid),)).fetchone()[0]) == 1
assert gzip.decompress(frozen(subtree+'evidence/'+digest(paid)+'.gz'))==paid
prec=json.loads(paid)
assert prec['input_sha256']==h and prec['basis_source']=='cold HNF' and prec['support']==n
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
    assert diag=='node budget exhausted'
    nodes=None
words=[]
above_cap_words=[]
rejected={}
for z in coeff:
    assert len(z)==n
    energy=sum(wi*sum(a*t for a,t in zip(row,z))**2 for wi,row in zip(w,tri))
    assert energy<=s*s*grade
    if any(z):
        assert next(t for t in reversed(z) if t)>0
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
published_min=old.execute('select q from entries where hnf_sha=? order by length(q),q limit 1',(h,)).fetchone()
old_paths=old.execute('select vector_file from entries where hnf_sha=? and q=?',(h,str(grade))).fetchall()
assert old_paths
archived=[ints(frozen(subtree+path).decode()) for path, in old_paths]
assert all(norm(w)==grade for w in archived)
for w in archived: hnf_check(w)
if rc==0: assert all(w in words for w in archived)
prior_words={tuple(ints(frozen(subtree+path).decode())) for path, in old.execute('select vector_file from entries where hnf_sha=?',(h,))}
prior_up_to_sign=prior_words | {tuple(-t for t in w) for w in prior_words}
overlap={q:sum(norm(w)==q and tuple(w) in prior_up_to_sign for w in all_physical) for q in sorted({norm(w) for w in all_physical})}
prior_certificate=minima.execute('select minimum_q from minima where hnf_sha=?',(h,)).fetchone()
assert prior_certificate is None
assert gzip.decompress((data/'input.hnf.gz').read_bytes())==original
pub=old.execute('select p.entrant,p.public_q,p.public_url,e.vector_file from current_public_entries p join entries e on p.public_entry_id=e.id where p.public_entry_id=? and p.rank=? and p.idx=? and p.seed=?',(params['public_witness_entry_id'],n,idx,seed)).fetchone()
assert pub[:3]==(params['public_entrant'],str(grade),params['public_url'])
public_wire=(data/'public-witness.txt').read_bytes()
assert public_wire==frozen(subtree+pub[3]) and digest(public_wire)==params['public_witness_sha256']
public_word=ints(public_wire.decode()); assert norm(public_word)==grade and public_word in archived
if rc==0:
    assert report['signed_shortest']==len(shell) and public_word in words
    assert {int(q):int(v) for q,v in report['grade_counts'].items()}=={q:sum(norm(v)==q for v in words) for q in set(map(norm,words))}
    assert coeff.count([0]*n)==1
clocks={key:clock(key) for key in ('native','worker','compiler')}
prior={hall:list(old.execute('select q,score from strict_pending where rank=? and hall=?',(n,hall)).fetchone()) for hall in ('SVP','Approx-SVP')}
def route(w):
    return 'SVP' if norm(w)<=int(svp) else 'Approx-SVP'
hall_words=[w for w in all_physical if norm(w)<=int(approx)]
scores={hall:min((norm(w) for w in hall_words if route(w)==hall),default=None) for hall in prior}
display=lambda q:(isqrt(4*q)+1)//2
improves=[hall for hall,q in scores.items() if q is not None and q<int(prior[hall][0]) and display(q)<prior[hall][1]]
audit=dict(format='hooiwagen.published-original-closed-ball-replay.v1',rank=n,index=idx,seed=seed,
    hnf_sha256=h,registry_commit=pin,public_commit=params['public_commit'],source_files=params['public_files'],
    cap=grade,paid_preparation_receipt=digest(paid),paid_full_prior_benchmark_cpu=prec['total_cpu'],
    basis_sha256=digest(raw_basis),basis=B,coefficient_rows=coeff,lower_form_packet=rows,
    native_completed_visits=nodes,native_diagnostic=diag,node_allowance=visits,worker_report=report,clocks=clocks,
    worker_exit=rc,kernel_exit=rc,signed_words=words,first_hnf_coefficients=digits,
    all_leading_minors_positive=True,full_integer_basis_verified=True,complete_closed_original_ball=rc==0,
    prior_pending=prior,prior_minimum_certificate=prior_certificate,organizer_svp_q_max=svp,organizer_approx_q_max=approx,
    squared_minimum=minimum if rc==0 else None,signed_first_shell=shell if rc==0 else None,
    signed_first_shell_count=len(shell) if rc==0 else None,best_returned=scores,improved_slots=improves,
    out_of_cap_raw_grades=rejected,all_signed_physical_leaf_words=all_physical,all_first_hnf_coefficients=all_digits,within_requested_cap_count=len(words),returned_signs_previously_archived_up_to_sign=overlap,previous_lowest_archived_grade=published_min[0],public_entry_id=params['public_witness_entry_id'],public_url=params['public_url'],public_entrant=pub[0],public_witness_sha256=digest(public_wire),prior_credit='Jean-Christophe Deneuville supplied the public rank-56 seed-zero witness. Its squared length supplied the inclusive upper bound. Hooiwagen used the original input and its previously prepared full basis.')
source=data/'independent-audit.json';source.write_text(json_text(audit));sd=digest(source.read_bytes())
out=data/'intake';(out/'evidence').mkdir(parents=True,exist_ok=True)
(out/'evidence'/(sd+'.gz')).write_bytes(gzip.compress(source.read_bytes(),mtime=0))
status='complete original closed ball' if rc==0 else 'native node guard'
reason='Released Hooiwagen complete-ball worker on the independently verified full original-HNF frame from the published cold benchmark. The inclusive bound is the squared norm of the public witness credited to Jean-Christophe Deneuville. Physical signed returns verified from raw coefficient rows.'
note=f'Previously paid full benchmark took {prec["total_cpu"]:.3f} CPU seconds. The published project worker took {clocks["worker"]["cpu"]:.2f} CPU seconds, {clocks["worker"]["wall"]:.2f} elapsed; compilation recorded separately. {status}. The radius comes from Jean-Christophe Deneuville’s public witness on this input.'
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
    csv.writer(fh,lineterminator='\n').writerow(['56-87-0','hooiwagen-stock-free/published-known-basis-closed-ball-10b-56-87-0',status+f', {len(words)} nonzero signed through requested cap, {len(hall_words)} eligible signed raw physical readbacks',len(hall_words),round(clocks['worker']['cpu'],2),'Ubuntu complete-ball worker. Paid run and compilation recorded separately.',clocks['worker']['wall'],scores['SVP'] or '',scores['Approx-SVP'] or '',h,'../../evidence/'+sd+'.gz',sd])
(out/'SHA256SUMS').write_text(''.join(digest(f.read_bytes())+'  '+str(f.relative_to(out))+'\n' for f in sorted(out.rglob('*')) if f.is_file() and f.name!='SHA256SUMS'))
print('Receipt',sd,'manifest',digest((out/'registry.jsonl').read_bytes()),'returned',scores,'nodes',nodes,'words',len(words),'min',audit['squared_minimum'],'improves',improves,'clocks',clocks)
