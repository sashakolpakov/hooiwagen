"""Read-only artifact binding and exact moment controls; no solver mains."""
import ast
import hashlib
import json
import time
from fractions import Fraction as F
from pathlib import Path
from flint import fmpq_mat
HERE=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mat(a):return fmpq_mat([[str(x) for x in r] for r in a])
def energy(g,w):return sum(F(str(g[i][j]))*w[i]*w[j] for i in range(len(w)) for j in range(len(w)))
def prony(moments,s,limit):
    if not any(moments):return {}
    for t in range(1,s+1):
        h=mat([[moments[i+j] for j in range(t)] for i in range(t)])
        if not h.det():continue
        c=h.inv()*mat([[-moments[i+t]] for i in range(t)])
        roots=[j for j in range(1,limit+1) if sum(c[i,0]*j**i for i in range(t))+j**t==0]
        if len(roots)!=t:continue
        v=mat([[j**i for j in roots] for i in range(t)])
        weights=v.inv()*mat([[moments[i]] for i in range(t)])
        answer={j:F(str(weights[i,0])) for i,j in enumerate(roots)}
        if all(sum(w*j**i for j,w in answer.items())==z for i,z in enumerate(moments)):return answer
    raise AssertionError('sparse reconstruction failed')
def main():
    start=time.perf_counter(); hashes=witnesses=embeddings=syntax=0; reports={}
    for sub in ['basis-direction-product-bank','sparse-factor-unary-theta']:
        folder=HERE/sub
        for name,wanted in read(folder/'freeze.json')['hashes'].items():
            assert digest(folder/name)==wanted,(sub,name)
            hashes+=1
        assert read(folder/'run/process.json')['status']=='PASS'
        assert read(folder/'run/independent_results.json')['status']=='PASS'
        panel=read(folder/'panel.json')['cases']; statuses=[]
        for i in range(8):
            r=read(folder/f'run/case_{i}.json')['result'];statuses.append(r['status'])
            if sub=='basis-direction-product-bank':
                g=panel[i]['input']['G'];value=F(r['incumbent_original_metric'])
            else:
                g=r['original_input']['G'];value=r.get('minimum',r['seed_energy'])
                if 'embedding' in r:
                    b=mat(r['embedding']);assert b.transpose()*b==mat(g);embeddings+=1
            w=r.get('witness',r.get('seed'));assert any(w) and energy(g,w)==value;witnesses+=1
        for path in folder.glob('*.py'):ast.parse(path.read_text());syntax+=1
        reports[sub]={'statuses':statuses,'results_sha256':digest(folder/'run/results.json'),
                      'independent_sha256':digest(folder/'run/independent_results.json')}
    unary=read(HERE/'sparse-factor-unary-theta/run/case_3.json')['result']
    assert unary['status']=='EXACT' and unary['minimum']==3 and unary['theta']['theta']==[1,0,0]
    composition=[]
    parent_g=read(HERE/'basis-direction-product-bank/panel.json')['cases'][6]['input']['G']
    for sub in ['arithmetic-rounded-products','basis-direction-product-bank']:
        r=read(HERE/sub/'run/case_6.json')['result'];child,=r['children']
        assert child['gram']==unary['original_input']['G'] and child['action']==unary['original_input']['J']
        assert F(child['denominator'])==1 and F(r['cap'])==2 and r['cover']
        assert F(r['incumbent_original_metric'])==3
        lifted=mat(child['basis'])*mat([[v] for v in unary['witness']])
        assert all(x.denominator==1 for rr in lifted.tolist() for x in rr)
        word=[int(lifted[i,0]) for i in range(lifted.nrows())];assert energy(parent_g,word)==3
        composition.append({'parent':sub,'certified_minimum':3,'lifted_witness':word})
    patterns=[(2,0,{}),(8,1,{3:-1}),(16,2,{1:1,5:-1}),
              (16,4,{1:-1,5:-1,6:1}),(32,3,{2:-1,6:-1,8:1}),
              (64,3,{1:2,17:-1,31:-1})]
    for n,s,values in patterns:
        moments=[sum(c*j**r for j,c in values.items()) for r in range(2*s)]
        assert prony(moments,s,n//2-1)==values
    result={'status':'PASS','seconds':time.perf_counter()-start,'sealed_hashes':hashes,
            'original_metric_witnesses':witnesses,'canonical_embedding_identities':embeddings,
            'syntax_files':syntax,'signed_moment_controls':len(patterns),'panels':reports,
            'new_composed_certificates':composition,'verifier_sha256':digest(Path(__file__)),
            'scope':'Read-only saved-artifact binding and six finite exact moment controls; no optimizer rerun.'}
    with (HERE/'profile_acquisition_verification.json').open('x') as out:json.dump(result,out,indent=2);out.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['panels','new_composed_certificates']}))
if __name__=='__main__':main()
