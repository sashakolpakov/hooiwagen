"""Copy immutable source/provenance only; no new candidate evaluation."""
import json
from pathlib import Path
from record_io import digest
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'unary-trace-square-acquisition';POW=ROOT.parent/'unary-trace-square-powers'
def read(p):return json.loads(p.read_text())
def ref(p):return dict(path='../'+p.parent.parent.name+'/run/'+p.name,sha256=digest(p))
def build():
    for p in (OLD,POW):
        for name in ('results.json','independent_results.json','outer_process.json','completion.json'):
            assert read(p/'run'/name)['status']=='PASS'
        assert read(p/'run/independent_results.json')['results_sha256']==digest(p/'run/results.json')
    prior=read(OLD/'run/case_0.json')['result'];assert prior['status']=='UNKNOWN' and len(prior['candidates'])==8
    power=read(POW/'run/power_row_0_002.json')['result'];assert power['source_row_index']==2
    sources=dict(acquisition_case=ref(OLD/'run/case_0.json'),power_row=ref(POW/'run/power_row_0_002.json'))
    bindings=[]
    for p in (OLD,POW):
        for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json'):
            bindings.append(dict(path='../'+p.name+'/'+name,sha256=digest(p/name)))
    costs={p.name:dict(outer_seconds=read(p/'run/outer_process.json')['outer_seconds'],
                     constructor_seconds=read(p/'freeze.json')['constructor_seconds'],
                     prepublication_seconds=read(p/'freeze.json')['constructor_and_prepublication_seconds']) for p in (OLD,POW)}
    return dict(original_input=prior['original_input'],sources=sources,bindings=bindings,row_index=2,power=256,
                controls=3,inherited_costs=costs,earlier_source_envelopes=read(POW/'panel.json')['inherited_costs']['earlier_source_envelopes'])
