"""Immutable source copying and a fixed metric perturbation, no solver."""
import json
from pathlib import Path
import exact as e
from record_io import digest
ROOT=Path(__file__).resolve().parent

def build():
    source=ROOT.parent/'sparse-factor-unary-theta/panel.json'
    data=json.loads(source.read_text());old=json.loads((source.parent/'freeze.json').read_text())
    assert digest(source)==old['hashes']['panel.json']
    picked={x['id']:x for x in data['cases']};cases=[];provenance=[]
    for index,key in enumerate(('saved-unary-4','saved-unary-6')):
        src=picked[key];g=e.mat(src['G']);j=e.mat(src['J'])
        if index==0:cap=6;new=g;label='unresolved_unary_degree8'
        else:
            new=g*(3*e.eye(g.nrows())+j+j.inv());assert e.integral(new)
            c=e.grid(new);inc=min(e.frac(new[k,k]) for k in range(new.nrows()))
            assert inc.denominator==1;cap=((int(inc)-1)//c)*c;label='perturbed_nonprincipal_degree32'
        e.gs(new)
        cases.append(dict(id=label,gram=e.rows(new),action=e.rows(j),cap=cap))
        inherited=next(x for x in data['inherited_case_costs'] if x['id']==key)
        provenance.append(dict(source_id=key,source_original_input=src,inherited=inherited,
                               construction='unchanged' if index==0 else 'G*(3I+J+J^-1)'))
    names=['arithmetic-rounded-products/run/case_4.json','arithmetic-rounded-products/run/case_4_process.json',
           'arithmetic-rounded-products/run/case_6.json','arithmetic-rounded-products/run/case_6_process.json']
    hashes={name:data['source_hashes'][name] for name in names}
    for name,h in hashes.items():assert digest(ROOT.parent/name)==h
    return e.encode(dict(cases=cases,bank=['x^2+w*y^2','x*y'],provenance=provenance,
                         source_panel_sha256=digest(source),source_freeze_sha256=digest(source.parent/'freeze.json'),
                         inherited_source_hashes=hashes,control_count=4))
