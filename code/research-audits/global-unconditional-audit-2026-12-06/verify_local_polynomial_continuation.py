"""Read saved artifacts only; never import or rerun a sealed computation."""
import ast
from fractions import Fraction as F
import hashlib
import json
from math import factorial
from pathlib import Path
import re
import sys
import time

ROOT=Path(__file__).resolve().parent
EXP=ROOT/'local-before-norm-acquisition'
RUN=EXP/'run'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def matrix(a):return [[F(x) for x in row] for row in a]
def transpose(a):return list(map(list,zip(*a)))
def multiply(a,b):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def determinant(a):
    a=[row[:] for row in a];out=F(1);n=len(a)
    for j in range(n):
        p=next((i for i in range(j,n) if a[i][j]),None)
        if p is None:return F(0)
        if p!=j:a[p],a[j]=a[j],a[p];out=-out
        pivot=a[j][j];out*=pivot
        for i in range(j+1,n):
            q=a[i][j]/pivot
            for k in range(j+1,n):a[i][k]-=q*a[j][k]
    return out
def energy(g,w):
    assert len(w)==len(g) and any(w) and all(F(x).denominator==1 for x in w)
    return sum(F(w[i])*g[i][j]*F(w[j]) for i in range(len(g)) for j in range(len(g)))
def entries(base,items):
    for x in items:
        p=base/x['path'];assert p.is_file() and p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
    return len(items)
def document(name):
    p=ROOT/name;t=p.read_text();t=re.sub(r'```.*?```','',t,flags=re.S);t=re.sub(r'`[^`]*`','',t);n=0
    for target in re.findall(r'\[[^\]\n]+\]\(([^)\s]+)\)',t):
        if target.startswith(('https://','http://','#','mailto:')):continue
        assert (p.parent/target.split('#',1)[0]).resolve().exists(),(name,target)
        n+=1
    return dict(path=name,sha256=sha(p),local_links=n)
def main():
    started=time.monotonic();output=ROOT/'local_polynomial_verification.json';assert not output.exists()
    result=dict(status='FAIL',scope='saved artifacts and direct rational checks only')
    try:
        freeze=read(EXP/'freeze.json');assert freeze['status']=='SEALED'
        result['frozen_hashes']=entries(EXP,freeze['files'])
        sources=[x['path'] for x in freeze['files'] if x['path'].endswith('.py')]
        for name in sources:ast.parse((EXP/name).read_text(),filename=name)
        result['python_asts']=len(sources)
        for label in ('initial','final'):
            result[label+'_inventory_entries']=entries(RUN,read(RUN/(label+'_inventory.json'))['files'])
        outer=read(RUN/'outer_process.json');pr=read(RUN/'panel_results.json')
        ind=read(RUN/'independent_results.json');agg=read(RUN/'results.json');panel=read(EXP/'panel.json')
        assert all(x['status']=='PASS' for x in (outer,pr,ind,agg))
        assert outer['exit_code']==0 and not outer['timed_out'] and outer['launch_or_wait_error'] is None
        assert outer['freeze_sha256']==sha(EXP/'freeze.json')
        assert outer['panel_results_sha256']==sha(RUN/'panel_results.json')
        assert pr['independent_sha256']==sha(RUN/'independent_results.json')
        assert read(RUN/'completion.json')['outer_process_sha256']==sha(RUN/'outer_process.json')
        for stream in ('stdout','stderr'):assert outer[stream+'_sha256']==sha(RUN/('outer.'+stream))
        for stage in ('producer','checker'):
            proc=read(RUN/(stage+'_process.json'));assert proc==pr[stage+'_process']
            assert proc['exit_code']==0 and not proc['timed_out'] and proc['launch_or_wait_error'] is None
            for stream in ('stdout','stderr'):assert proc[stream+'_sha256']==sha(RUN/proc[stream])
        ph=sha(EXP/'panel.json');assert agg['panel_sha256']==ind['panel_sha256']==ph
        assert agg['freeze_sha256']==sha(EXP/'freeze.json') and ind['results_sha256']==sha(RUN/'results.json')
        assert len(panel['cases'])==len(agg['cases'])==2
        cases=[];words=0;scores=0;grams=0
        for i,item in enumerate(agg['cases']):
            assert item['index']==i and item['path']==f'case_{i}.json'
            path=RUN/item['path'];assert sha(path)==item['sha256'];env=read(path)
            assert env['status']=='completed' and env['panel_sha256']==ph
            rec=env['result'];assert rec['original_input']==panel['cases'][i]
            g=matrix(panel['cases'][i]['gram']);cap=int(panel['cases'][i]['cap'])
            assert energy(g,rec['incumbent']['original_word'])==F(rec['incumbent']['energy']);words+=1
            u=matrix(rec['lll']['transform']);tr=matrix(rec['trace_gram'])
            assert abs(determinant(u))==1 and multiply(multiply(u,tr),transpose(u))==matrix(rec['lll']['gram'])
            assert abs(determinant(matrix(rec['value_acquisition']['module']['basis'])))==2
            passing=[];assert len(rec['candidates'])==8
            for j,c in enumerate(rec['candidates']):
                assert c['index']==j
                nk=F(c['norm_kappa']);cn=F(c['coefficient_ideal']['norm']);vn=F(c['value_ideal']['norm'])
                assert nk>0 and cn>0 and vn>0 and nk*cap**6/cn==F(c['score_coefficient'])
                sv=nk*cap**6/vn;assert sv==F(c['score_value']) and c['accepted']==(sv<1)
                if sv<1:passing.append(j)
                scores+=1
            assert passing==rec['passing_rows']
            for ch in rec['children']:
                b=matrix(ch['basis']);cg=multiply(multiply(transpose(b),g),b)
                assert cg==matrix(ch['gram']) and determinant(cg)==F(ch['bound']['determinant'])
                assert energy(g,ch['original_word'])==F(ch['energy']);words+=1;grams+=1
            if i==0:
                assert rec['status']=='EXACT' and F(rec['minimum'])==3 and passing==[0,1,2,3]
                assert len(rec['children'])==3 and all(c['bound']['lower']>=3 for c in rec['children'])
                assert all(rec['children'][j]['bound']['lower']>cap for j in (0,1))
                assert F(rec['children'][2]['bound']['determinant'])==49
                assert F(rec['candidates'][0]['score_coefficient'])>1>F(rec['candidates'][0]['score_value'])
                assert rec['incumbent']['original_word']==[1,1,0,-1,1,0,0,0]
            else:
                assert rec['status']=='UNKNOWN' and not passing and not rec['children']
                assert F(rec['incumbent']['energy'])==1 and ind['cases'][i]['complete_ball_points']==129
            assert ind['cases'][i]['case_sha256']==sha(path)
            cases.append(dict(index=i,status=rec['status'],upper=str(rec['incumbent']['energy']),passing_rows=passing))
        assert len(ind['corruptions'])==3
        denominator=factorial(20)//factorial(5)**4
        assert denominator==11732745024 and factorial(20)%factorial(5)**4==0
        assert 60**5==777600000<315*19**5==779971185
        assert 315**4==9845600625<denominator
        chi=F(60,19)**20/denominator;assert 0<chi<1
        result['four_block_fifth_power_score']=str(chi)
        result.update(cases=cases,original_word_checks=words,rational_score_checks=scores,child_gram_checks=grams)
        result['documents']=[document(name) for name in sys.argv[1:]]
        result['document_count']=len(result['documents']);result['local_links']=sum(x['local_links'] for x in result['documents'])
        result['status']='PASS'
    except BaseException as exc:
        result['error']=repr(exc);raise
    finally:
        result['seconds']=time.monotonic()-started
        with output.open('x') as out:json.dump(result,out,indent=2,sort_keys=True);out.write('\n')
        print(json.dumps(result,sort_keys=True))
if __name__=='__main__':main()
