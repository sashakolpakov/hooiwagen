"""Frozen saved-input copy and four fixed constructor recipes, never a search."""
import json
from pathlib import Path
from record_io import digest
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'unary-trace-square-acquisition';POWER=ROOT.parent/'unary-trace-square-powers'
def read(p):return json.loads(p.read_text())
def identity(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def multiply(a,b):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def transpose(a):return list(map(list,zip(*a)))
def standard(n):return [[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)]
def controls():
    out=[]
    for index,(name,n,cap) in enumerate([('canonical_boundary',8,4),('canonical_pass',8,2),('fractional_chart',8,2),('mixed_branches',32,2)]):
        u=identity(n);ui=identity(n)
        if index==2:u[1][0]=2;ui[1][0]=-2
        g=multiply(transpose(u),u);j=multiply(multiply(ui,standard(n)),u)
        out.append(dict(index=index,id=name,original_input=dict(id=name,gram=g,action=j,cap=cap),
                        physical_transport=u,recipe='I+2e1e0T' if index==2 else 'identity'))
    return out

def build():
    bindings=[]
    for folder in (OLD,POWER):
        for name in ('results.json','independent_results.json','outer_process.json','completion.json'):
            assert read(folder/'run'/name)['status']=='PASS'
        assert read(folder/'run/independent_results.json')['results_sha256']==digest(folder/'run/results.json')
        for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json','run/case_1.json'):
            bindings.append(dict(path='../'+folder.name+'/'+name,sha256=digest(folder/name)))
    prior=read(OLD/'run/case_1.json')['result'];assert prior['status']=='UNKNOWN'
    data=prior['original_input'];assert data['id']=='perturbed_nonprincipal_degree32' and int(data['cap'])==8
    assert set(data)=={'id','gram','action','cap'}
    assert prior['original_bound']==dict(determinant=23725150497409,energy_grid=1,lower=3)
    costs={folder.name:dict(outer_seconds=read(folder/'run/outer_process.json')['outer_seconds'],
        constructor_seconds=read(folder/'freeze.json')['constructor_seconds'],
        prepublication_seconds=read(folder/'freeze.json')['constructor_and_prepublication_seconds']) for folder in (OLD,POWER)}
    return dict(original_input=data,source=dict(path='../'+OLD.name+'/run/case_1.json',sha256=digest(OLD/'run/case_1.json')),
                bindings=bindings,inherited_costs=costs,earlier_source_envelopes=read(POWER/'panel.json')['inherited_costs']['earlier_source_envelopes'],
                controls=controls(),offer_indices=list(range(36)),control_ids=['canonical_boundary','canonical_pass','fractional_chart','mixed_branches'],
                caps=dict(prepare=5,controls=15,directions=60,readout=15,checker=120,aggregate=225))
