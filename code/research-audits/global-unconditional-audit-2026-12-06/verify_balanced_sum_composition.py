"""Bind the freshly certified unary lattice to both balanced parent blocks."""
import hashlib
import json
import time
from pathlib import Path
from flint import fmpq_mat
HERE=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mat(a):return fmpq_mat([[str(x) for x in r] for r in a])
def main():
    start=time.perf_counter()
    pp=HERE/'basis-direction-product-bank/panel.json'
    cp=HERE/'arithmetic-rounded-products/run/case_6.json'
    up=HERE/'sparse-factor-unary-theta/run/case_3.json'
    ip=HERE/'sparse-factor-unary-theta/run/independent_results.json'
    panel=read(pp)['cases']; child,=read(cp)['result']['children']; unary=read(up)['result']
    assert read(ip)['status']=='PASS' and unary['status']=='EXACT' and unary['minimum']==3
    assert unary['theta']['theta']==[1,0,0]
    assert child['gram']==unary['original_input']['G'] and child['action']==unary['original_input']['J']
    n=unary['n']; x=mat(child['basis'][:n]); assert x.det() in [-1,1]
    assert not any(z for row in mat(child['basis'][n:]).tolist() for z in row)
    t=mat([[x[i%n,j%n] if i//n==j//n else 0 for j in range(2*n)] for i in range(2*n)])
    assert t.det() in [-1,1]
    for key in ['G','J']:
        original=mat(panel[7]['input'][key]); target=mat(unary['original_input'][key])
        target2=mat([[target[i%n,j%n] if i//n==j//n else 0 for j in range(2*n)] for i in range(2*n)])
        if key=='G':assert t.transpose()*original*t==target2
        else:assert original*t==t*target2
    w=t*mat([[v] for v in unary['witness']]+[[0] for _ in range(n)])
    assert all(z.denominator==1 for row in w.tolist() for z in row)
    assert (w.transpose()*mat(panel[7]['input']['G'])*w)[0,0]==3
    result={'status':'PASS','certified_minimum':3,'parent_id':panel[7]['id'],
            'seconds':time.perf_counter()-start,'unimodular_block_determinant':str(x.det()),
            'original_witness':[int(w[i,0]) for i in range(2*n)],
            'bindings':{str(p.relative_to(HERE)):sha(p) for p in [pp,cp,up,ip]},
            'verifier_sha256':sha(Path(__file__)),
            'proof':'Exact marked orthogonal sum of two copies of the newly certified unary input.',
            'scope':'Saved-certificate composition only; no new optimizer or unary run.'}
    with (HERE/'balanced_sum_composition.json').open('x') as out:json.dump(result,out,indent=2);out.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['bindings','original_witness']}))
if __name__=='__main__':main()
