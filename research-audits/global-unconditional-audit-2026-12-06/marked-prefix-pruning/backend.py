"""Exact preparation/search worker; outer runner enforces process-group caps."""
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import subprocess
from time import perf_counter
from flint import fmpz_mat, fmpq, fmpq_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
COUNTERS=['attempted_node_entries','candidate_attempts','child_calls','prefix_grid_tests',
          'prefix_cap_tightenings','prefix_grid_rejects','fischer_tests','fischer_rejects',
          'determinant_rejects','incumbent_improvements','nonzero_leaves',
          'checkpoint_publications','energy_rejects','affine_tail_updates',
          'fischer_tail_updates','global_grid_tightenings']

def atomic_json(path,value):
    path=Path(path);temp=path.with_suffix(path.suffix+'.pending')
    temp.write_text(json.dumps(value,sort_keys=True)+'\n')
    os.replace(temp,path)

def matrix_literal(rows):
    return 'matrix(0,0)' if not rows else '['+';'.join(','.join(map(str,row)) for row in rows)+']'

def energy(g,v):
    return sum(x*g[i][j]*y for i,x in enumerate(v) for j,y in enumerate(v))

def check_witness(g,best,v):
    assert type(best) is int and best>0
    assert len(v)==len(g) and all(type(x) is int for x in v) and any(v)
    assert energy(g,v)==best

def qmatrix(rows):
    return fmpq_mat([[fmpq(str(x)) for x in row] for row in rows])

def verify_prepared(fixture,data):
    g=fmpz_mat(fixture['gram']);u=fmpz_mat(data['basis']);h=fmpz_mat(data['gram']);d=g.nrows()
    assert abs(int(u.det()))==1 and u.transpose()*g*u==h
    tri=[[Fraction(x) for x in row] for row in data['tri']]
    assert len(tri)==d and all(len(row)==d for row in tri)
    upper=[[int(i==j) if i>=j else tri[i][j] for j in range(d)] for i in range(d)]
    diagonal=[[tri[i][i] if i==j else 0 for j in range(d)] for i in range(d)]
    assert all(tri[i][i]>0 for i in range(d))
    uq=qmatrix(upper)
    assert uq.transpose()*qmatrix(diagonal)*uq==qmatrix(data['gram'])
    n,delta,lowerq,roota,content,prefix,smith,enabled=data['metadata']
    left,right,sd=map(fmpz_mat,data['smith_transform'])
    assert abs(int(left.det()))==abs(int(right.det()))==1 and left*h*right==sd
    assert all(sd[i,j]==0 for i in range(d) for j in range(d) if i!=j)
    assert sorted(abs(int(sd[i,i])) for i in range(d))==smith
    assert all(smith[i]>0 and smith[i+1]%smith[i]==0 for i in range(d-1))
    if n:
        j=fmpz_mat(fixture['action']);jj=fmpz_mat(data['action'])
        identity=fmpz_mat([[int(i==k) for k in range(d)] for i in range(d)])
        assert n==fixture['degree'] and n>0 and not n&(n-1) and d%n==0
        assert j**n==-identity and j.transpose()*g*j==g and j*u==u*jj
        product=1
        for value in smith[:n]: product*=value
        assert delta==product and (lowerq-1)**n<delta<=lowerq**n
        if enabled:
            turn=jj**(n//4)
            cross=qmatrix((h*turn+turn.transpose()*h).tolist())/2
            assert uq.transpose()*qmatrix(data['fischer'])*uq==cross
            assert (roota-1)**(n//2)<delta<=roota**(n//2)
    else:
        assert fixture['action'] is None and delta==lowerq==1 and not enabled
    check_witness(fixture['gram'],*data['initial'])

def prepare(fixture,folder):
    started=perf_counter();folder=Path(folder)
    script='cfg_gram='+matrix_literal(fixture['gram'])+';\n'
    script+='cfg_action='+matrix_literal(fixture['action'] or [])+';\n'
    script+='cfg_degree='+str(fixture['degree'] or 0)+';\n'
    script+='cfg_use_lll='+str(int(fixture['name']!='ordinary-prefix-modulus'))+';\n'
    script+=(HERE/'prepare.gp').read_text()
    (folder/'generated.gp').write_text(script)
    with (folder/'gp.stdout').open('w') as stdout,(folder/'gp.stderr').open('w') as stderr:
        process=subprocess.run(['gp','-fq','-s','512000000'],input=script,text=True,
                               stdout=stdout,stderr=stderr,cwd=ROOT)
    gp_seconds=perf_counter()-started
    output=(folder/'gp.stdout').read_text();errors=(folder/'gp.stderr').read_text()
    if process.returncode or errors.strip(): raise RuntimeError(output[-1000:]+errors[-1000:])
    data={line.split('=',1)[0]:json.loads(line.split('=',1)[1]) for line in output.splitlines() if '=' in line}
    checked=perf_counter();verify_prepared(fixture,data)
    data['verification_seconds']=perf_counter()-checked
    data['gp_process_seconds']=gp_seconds
    data['total_seconds']=perf_counter()-started
    data['basis_sha256']=sha256(json.dumps(data['basis']).encode()).hexdigest()
    data['status']='complete'
    atomic_json(folder/'prepared.json',data)
    return data

def run_search(fixture,prepared,folder,mode,node_limit,soft_deadline):
    started=perf_counter();folder=Path(folder)
    n,delta,lowerq,roota,content,prefix,smith,enabled=prepared['metadata']
    best,winner=prepared['initial'];check_witness(fixture['gram'],best,winner)
    checkpoint=folder/'checkpoint.json';temporary=folder/'checkpoint.tmp'
    assert json.loads(checkpoint.read_text())[:2]==[best,winner]
    assignments={
        'd':str(len(fixture['gram'])),'n':str(n),'mode':str(mode),
        'node_limit':str(node_limit),'soft_deadline':str(soft_deadline),
        'original':matrix_literal(fixture['gram']),'h':matrix_literal(prepared['gram']),
        'basis':matrix_literal(prepared['basis']),'tri':matrix_literal(prepared['tri']),
        'fischer':matrix_literal(prepared['fischer']),'enabled':str(enabled),
        'delta':str(delta),'lowerq':str(lowerq),'roota':str(roota),
        'grid_content':str(content),'prefix':json.dumps(prefix),
        'best':str(best),'winner':json.dumps(winner)+'~',
        'checkpoint_temp':json.dumps(str(temporary)),
        'checkpoint_move':json.dumps('/bin/mv -f '+shlex.quote(str(temporary))+' '+shlex.quote(str(checkpoint)))}
    script='\n'.join(k+'='+v+';' for k,v in assignments.items())+'\n'+(HERE/'search.gp').read_text()
    (folder/'generated.gp').write_text(script)
    with (folder/'gp.stdout').open('w') as stdout,(folder/'gp.stderr').open('w') as stderr:
        process=subprocess.run(['gp','-fq','-s','512000000'],input=script,text=True,
                               stdout=stdout,stderr=stderr,cwd=ROOT)
    output=(folder/'gp.stdout').read_text();errors=(folder/'gp.stderr').read_text()
    if process.returncode or errors.strip(): raise RuntimeError(output[-1000:]+errors[-1000:])
    records=[json.loads(line[7:]) for line in output.splitlines() if line.startswith('result=')]
    assert len(records)==1
    status,best,winner,counts,stop,certified,gp_ms=records[0]
    check_witness(fixture['gram'],best,winner)
    assert json.loads(checkpoint.read_text())[:2]==[best,winner]
    result=dict(status=status,minimum=best if status=='complete' else None,
                incumbent=best,witness=winner,counts=dict(zip(COUNTERS,counts)),
                counter_scope='all executed search work',stop_code=stop,
                globally_certified=bool(certified),gp_search_seconds=gp_ms/1000,
                worker_seconds=perf_counter()-started,initial_bound=prepared['initial'][0],
                shared_basis_sha256=prepared['basis_sha256'],mode=mode,node_limit=node_limit)
    atomic_json(folder/'result.json',result)
    return result
