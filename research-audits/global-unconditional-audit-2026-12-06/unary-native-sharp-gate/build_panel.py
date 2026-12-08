"""Immutable saved-data supplier only; no candidate evaluation."""
import json
from pathlib import Path
from record_io import digest
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'unary-trace-square-acquisition';POWER=ROOT.parent/'unary-trace-square-powers'
def read(p):return json.loads(p.read_text())
def build():
    bindings=[]
    for folder in (OLD,POWER):
        for name in ('results.json','independent_results.json','outer_process.json','completion.json'):
            assert read(folder/'run'/name)['status']=='PASS'
        assert read(folder/'run/independent_results.json')['results_sha256']==digest(folder/'run/results.json')
        for name in ('freeze.json','panel.json','run/results.json','run/independent_results.json','run/outer_process.json','run/completion.json','run/case_1.json'):
            bindings.append(dict(path='../'+folder.name+'/'+name,sha256=digest(folder/name)))
    prior=read(OLD/'run/case_1.json')['result'];assert prior['status']=='UNKNOWN' and len(prior['trace_gram'])==32
    source=dict(path='../'+OLD.name+'/run/case_1.json',sha256=digest(OLD/'run/case_1.json'))
    costs={folder.name:dict(outer_seconds=read(folder/'run/outer_process.json')['outer_seconds'],
             constructor_seconds=read(folder/'freeze.json')['constructor_seconds'],
             prepublication_seconds=read(folder/'freeze.json')['constructor_and_prepublication_seconds']) for folder in (OLD,POWER)}
    return dict(original_input=prior['original_input'],source=source,bindings=bindings,inherited_costs=costs,
        earlier_source_envelopes=read(POWER/'panel.json')['inherited_costs']['earlier_source_envelopes'],
        native=dict(delta='127/128',eta='33/64',rep='gram',gram='exact',transform=True,python_flint='0.9.0',flint='3.6.0'),
        row_indices=list(range(32)),control_ids=['S_boundary','P_pass','S_plus_2w2P_mixed','nonconstant_scalar_P'])
