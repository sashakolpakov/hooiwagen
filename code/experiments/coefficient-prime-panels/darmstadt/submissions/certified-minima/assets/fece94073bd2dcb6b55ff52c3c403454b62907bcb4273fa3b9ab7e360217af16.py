"""Validate the final original-input result and measured clocks from the unmodified public checker."""
import csv
import gzip
import hashlib
import json
import sqlite3
import subprocess
import sys
from collections import Counter
from math import factorial
from pathlib import Path
from flint import fmpz_mat
from public_forms import lower_form, verify_small_search_range

here = Path(__file__).resolve().parent
repo = next(p/'hooiwagen-benchmarks' for p in here.parents if (p/'hooiwagen-benchmarks').is_dir())
rel = 'code/experiments/coefficient-prime-panels/darmstadt/'
home = repo/rel/'submissions'
sys.path.insert(0, str(home))
from registry import entry_id, normalize
from verification import Basis, vector_text

def sha(raw):
    return hashlib.sha256(raw).hexdigest()
def digest(path):
    return sha(path.read_bytes())
def read(name):
    return json.loads((here/name).read_bytes())
def clock(name):
    data=(here/(name+'-clock.txt')).read_text().splitlines()
    elapsed,user,system,code=data[-1].split()
    return dict(wall=float(elapsed),cpu=round(float(user)+float(system),2),exit=int(code),original=data)
def encoded(data):
    return json.dumps(data,separators=(',',':')).encode()

j=read('inputs.json')
rank,index,seed=j['fixture']
cap=j['supplied_numeric_cap']
original=Basis.read((here/'original.hnf').read_bytes())
assert (original.rank,original.index,original.seed)==(rank,index,seed)==(56,116,11)
assert original.sha==j['hnf_sha']
assert gzip.decompress((here/'input.hnf.gz').read_bytes())==(here/'original.hnf').read_bytes()
prior=read('paid-final.json')
assert digest(here/'paid-final.json')==j['paid_final_sha'] and prior['native_result_sha256']==j['paid_result_sha']
assert prior['q']==cap==3998138 and original.verify(prior['signed_vector'],cap)==(cap,prior['hnf_first_coefficient'])
basis=[list(map(int,r.split())) for r in (here/'basis.txt').read_bytes().splitlines()]
M=fmpz_mat(basis)
assert len(basis)==rank and all(len(r)==rank and original.verify(r) for r in basis) and abs(M.det())==original.column[0]
for name,dig in j['file_hashes'].items():
    if name!='closed_ball.native': assert digest(here/name)==dig
for name in ('closed_ball.cpp','public_forms.py','count_panel.py'):
    assert (here/name).read_bytes()==subprocess.check_output(['git','-C',str(repo),'show',j['commit']+':'+rel+name])
assert (here/'hash-checks.txt').read_text().splitlines()==[name+': OK' for name in j['file_hashes']]
# Recompute the public input packet and compare the digest observed at the native pipe.
G=M*M.transpose()
scale,weights,tri=lower_form(G)
verify_small_search_range(cap,scale,weights,tri)
lines=[[rank,scale,cap,j['node_limit']],weights,*[row[i:] for i,row in enumerate(tri)]]
wire='\n'.join(' '.join(map(str,row)) for row in lines).encode()
packet_sha=sha(wire)
assert packet_sha==(here/'native-input.sha256').read_text().split()[0] and j['node_limit']==10_000_000_000
A=fmpz_mat(tri)
D=scale*scale*G-A.transpose()*fmpz_mat([[w*t for t in row] for w,row in zip(weights,tri)])
for size in range(1,rank+1):
    assert fmpz_mat([[D[i,j] for j in range(size)] for i in range(size)]).det()>0
sv=j['organizer_svp_q_max']
approx=j['organizer_approx_q_max']
pif=31415926535897932384626433832795028841971
m=rank//2
threshold=(441*10**40)**m*factorial(m)*original.column[0]
assert (sv*400*(pif+1))**m<threshold<((sv+1)*400*pif)**m and cap<=sv and approx==original.cutoff
clocks={n:clock(n) for n in ('worker','native')}
rc=int((here/'terminal.exit').read_text())
assert rc==int((here/'native.exit').read_text())==clocks['worker']['exit']==clocks['native']['exit']
diag=(here/'kernel.stderr').read_text().strip()
worker=None
words=[];shell=[];grades=Counter();minimum=None;nodes=None
if rc==0:
    worker=read('worker.json')
    assert worker['task']=='complete_closed_ball' and worker['common_scale']==1 and worker['prepare_command'] is None
    assert worker['rank']==rank and worker['cap']==cap and worker['input_sha256']==original.sha
    assert worker['enumerator_input_sha256']==packet_sha
    mat=('['+'\n'.join('['+' '.join(map(str,r))+']' for r in basis)+']\n').encode()
    assert worker['basis_sha256']==sha(mat)
    import re
    nodes,leaves=map(int,re.findall(r'[0-9]+',diag))
    assert 0<nodes<=j['node_limit'] and worker['nodes']==nodes and worker['lower_form_leaves_including_zero']==leaves
    words=read('words.json')
    assert len(set(map(tuple,words)))==len(words)==worker['population'] and words==sorted(words)
    for word in words:
        q,_=original.verify(word)
        assert q<=cap and [-z for z in word] in words
        grades[str(q)]+=1
    assert prior['signed_vector'] in words and grades==worker['grade_counts']
    minimum=min(map(int,grades))
    shell=[w for w in words if sum(t*t for t in w)==minimum]
    assert len(shell)==worker['signed_shortest'] and minimum==worker['squared_minimum'] and sha(encoded(shell))==worker['shell_sha256'] and sha(encoded(words))==worker['ball_sha256']
    status='complete original closed ball'
else:
    assert rc==1 and diag=='node budget exhausted' and not (here/'words.json').exists() and not (here/'worker.json').read_bytes()
    status='native node budget exhausted at 10B, no final signed output'
unpacked=dict(format='hooiwagen.published-original-final-receipt.v1',rank=rank,index=index,seed=seed,hnf_sha256=original.sha,
              cap=cap,organizer_svp_q_max=sv,organizer_approx_q_max=approx,source_commit=j['commit'],file_hashes=j['file_hashes'],
              node_allowance=j['node_limit'],native_input_sha256=packet_sha,full_integer_basis_verified=True,
              all_leading_minors_positive=True,basis_source=j['basis_source'],paid_result_sha256=j['paid_result_sha'],paid_cpu=j['paid_cpu'],
              paid_wall=j['paid_wall'],signed_vector_supplied=False,clocks=clocks,native_diagnostic=diag,worker_exit=rc,
              complete_closed_original_ball=rc==0,worker_report=worker,squared_minimum=minimum,signed_first_shell=shell,
              signed_first_shell_count=len(shell) if rc==0 else None,first_hnf_coefficients=[original.verify(w)[1] for w in shell],
              native_completed_visits=nodes,original_witness_in_minimum_shell=prior['signed_vector'] in shell if rc==0 else None,
              started_utc=(here/'started.utc').read_text().strip(),ended_utc=(here/'ended.utc').read_text().strip(),origin=j['registry_pin'])
src=here/'independent-audit.json';src.write_text(json.dumps(unpacked,indent=2)+'\n');source_sha=digest(src)
out=here/'intake';(out/'evidence').mkdir(exist_ok=True,parents=True)
(out/'evidence'/(source_sha+'.gz')).write_bytes(gzip.compress(src.read_bytes(),mtime=0))
note='Released original-ball worker on a previously acquired full Hooiwagen basis from a cold HNF-only run. The preceding final SVP qualifier furnished only the numerical radius. The worker returns both signs on a complete exit.'
reviews=[];docs=[]
for w in shell:
    doc=dict(index=index,seed=seed,hnf=str(here/'input.hnf.gz'),hnf_sha=original.sha,q=minimum,word=w,review_hall='SVP',disposition='candidate' if minimum<int(prior['previous_rank56_selection_q']) else 'research',source_group='project',ideal_use='yes',attribution='Hooiwagen',method='Released complete-ball check on last paid full basis; original signed minimum shell.',note=note,form_note=note,source=str(src),source_sha=source_sha)
    value,_,_=normalize(doc,out,{}, {},{},home,{})
    assert value['id']==entry_id(original.sha,sha(vector_text(w).encode()))
    docs.append(doc);reviews.append([value['id'],source_sha,'hooiwagen_only',note,source_sha])
(out/'registry.jsonl').write_text(''.join(encoded(v).decode()+'\n' for v in docs))
(out/'acquisition-reviews.tsv').write_text(''.join('\t'.join(v)+'\n' for v in reviews))
with (out/'trials.csv').open('w',newline='') as f:
    csv.writer(f,lineterminator='\n').writerow(['56-116-11','hooiwagen-stock-free/published-final-original-ball-10b-56-116-11',status,len(docs),clocks['worker']['cpu'],'Ubuntu complete-ball worker including setup and native kernel. Earlier paid finite acquisition measured separately; reused verified binary.',clocks['worker']['wall'],minimum or '','',original.sha,'../../evidence/'+source_sha+'.gz',source_sha])
(out/'SHA256SUMS').write_text(''.join(digest(p)+'  '+str(p.relative_to(out))+'\n' for p in sorted(out.rglob('*')) if p.is_file() and p.name!='SHA256SUMS'))
print(status,minimum,len(shell),nodes,diag,clocks,'intake',digest(out/'SHA256SUMS'))
