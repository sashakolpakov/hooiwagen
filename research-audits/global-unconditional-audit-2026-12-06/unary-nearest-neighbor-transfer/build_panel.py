"""Four immutable inputs; no transfer, old solver or historical checker import."""
import json
from pathlib import Path
import exact as e
from record_io import digest
ROOT=Path(__file__).resolve().parent;BASE=ROOT.parent

def read(p):return json.loads(p.read_text())
def shift(n):return e.mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
def build():
    old=BASE/'sparse-factor-unary-theta';acq=BASE/'unary-trace-square-acquisition'
    oldcase=read(old/'run/case_3.json');newcase=read(acq/'run/case_1.json')
    source=oldcase['result'];original=source['original_input'];new=newcase['result']['original_input']
    assert source['status']=='EXACT' and int(source['minimum'])==3
    assert oldcase['id']==original['id']=='saved-unary-6' and new['id']=='perturbed_nonprincipal_degree32'
    assert read(acq/'panel.json')['provenance'][1]['source_original_input']==original
    assert read(old/'run/independent_results.json')['status']==read(acq/'run/independent_results.json')['status']=='PASS'
    cases=[]
    for i,n in enumerate((4,2,4)):
        t=shift(n);eye=e.eye(n)
        if i==0:b=eye
        elif i==1:b=e.mat([[3,-4],[4,3]])/5
        else:b=(2*eye-t)*(2*eye-t.transpose()).inv()
        cases.append(dict(index=i,id=('integral_index1','gaussian_index5','quartic_index17')[i],
            B=e.rows(b),G0=e.rows(eye),J=e.rows(t),G=e.rows(3*eye+t+t.transpose()),
            expected_index=(1,5,17)[i],expected_upper=3,inherited_lower=1))
    cases.append(dict(index=3,id=new['id'],B=source['embedding'],G0=original['G'],J=original['J'],G=new['gram'],
                      expected_index=193,expected_upper=9,inherited_lower=7))
    paths=['sparse-factor-unary-theta/panel.json','sparse-factor-unary-theta/freeze.json',
           'sparse-factor-unary-theta/run/case_3.json','sparse-factor-unary-theta/run/independent_results.json',
           'sparse-factor-unary-theta/run/results.json','sparse-factor-unary-theta/run/process.json',
           'unary-trace-square-acquisition/panel.json','unary-trace-square-acquisition/freeze.json',
           'unary-trace-square-acquisition/run/case_1.json','unary-trace-square-acquisition/run/independent_results.json',
           'unary-trace-square-acquisition/run/results.json','unary-trace-square-acquisition/run/outer_process.json',
           'unary-trace-square-powers/freeze.json','unary-trace-square-powers/run/outer_process.json',
           'unary-index-four-orbit-products/freeze.json','unary-index-four-orbit-products/run/outer_process.json']
    bindings=[dict(path='../'+name,sha256=digest(BASE/name)) for name in paths]
    return e.encode(dict(cases=cases,bindings=bindings,radius=3,transition_cap=20000000,table_payload_cap=33554432,
        caps=dict(seal=10,prepare=10,compile=15,producer=30,readout=5,checker=60,outer=130),
        source_minimum_used_only_for_inherited_bound=dict(base_id='saved-unary-6',base_minimum=source['minimum'],
            proof='qprime(x)=q0(x)+q0((I+J)x); second term positive even',derived_lower=7),
        inherited_records=dict(canonical_run=read(old/'run/process.json'),canonical_fixture=read(old/'freeze.json')['fixture_and_hash_seconds'],
            original_children=read(old/'panel.json')['inherited_case_costs'],
            later_outer={name:read(BASE/name/'run/outer_process.json')['outer_seconds'] for name in
                ('unary-trace-square-acquisition','unary-trace-square-powers','unary-index-four-orbit-products')})))
