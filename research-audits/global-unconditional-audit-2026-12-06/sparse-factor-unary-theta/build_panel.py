"""Fixture-only construction, with no solver import."""
import hashlib,json
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def shift(n):return [[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)]
def build():
    cases=[];sources={};inherited=[]
    for k in (1,4,5,6):
        path=ROOT/f'arithmetic-rounded-products/run/case_{k}.json'
        old=json.loads(path.read_text());child=old['result']['children'][0]
        cases.append(dict(id=f'saved-unary-{k}',G=child['gram'],J=child['action']))
        sources[str(path.relative_to(ROOT))]=sha(path)
        process=ROOT/f'arithmetic-rounded-products/run/case_{k}_process.json'
        sources[str(process.relative_to(ROOT))]=sha(process)
        inherited.append(dict(id=cases[-1]['id'],source_case_seconds=json.loads(process.read_text())['seconds']))
    for scale in (1,3):cases.append(dict(id=f'gaussian-{scale}',G=[[scale,0],[0,scale]],J=shift(2)))
    for n in (8,32):
        h=[0]*n;h[0]=3;h[1]=h[2]=1;h[n-1]=h[n-2]=-1
        g=[[h[(i-j)%n]*(1 if i>=j else -1) for j in range(n)] for i in range(n)]
        cases.append(dict(id=f'local-obstruction-{n}',G=g,J=shift(n)))
    return dict(cases=cases,source_hashes=sources,inherited_case_costs=inherited,
        cost_scope='Inherited full case costs separately reported; no archived solutions passed to solver.')
