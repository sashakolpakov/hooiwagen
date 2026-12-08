"""Copy immutable acquired rows/provenance; evaluate no new candidate."""
import json
from pathlib import Path
from record_io import digest
ROOT=Path(__file__).resolve().parent;OLD=ROOT.parent/'unary-trace-square-acquisition'
def read(p):return json.loads(p.read_text())
def build():
    aggregate=read(OLD/'run/results.json');checked=read(OLD/'run/independent_results.json')
    outer=read(OLD/'run/outer_process.json');seal=read(OLD/'freeze.json');oldpanel=read(OLD/'panel.json')
    assert aggregate['status']==checked['status']==outer['status']=='PASS'
    assert checked['results_sha256']==digest(OLD/'run/results.json')
    assert checked['freeze_sha256']==digest(OLD/'freeze.json') and checked['panel_sha256']==digest(OLD/'panel.json')
    cases=[];sources=[]
    for index,item in enumerate(aggregate['cases']):
        path=OLD/'run'/item['path'];assert digest(path)==item['sha256']
        prior=read(path)['result'];assert prior['status']=='UNKNOWN' and not prior['passing_rows']
        assert len(prior['candidates'])==(8,32)[index]
        cases.append(prior['original_input'])
        sources.append(dict(path='../unary-trace-square-acquisition/run/'+item['path'],sha256=digest(path)))
    binding={name:digest(OLD/name) for name in ('freeze.json','panel.json','run/results.json',
             'run/independent_results.json','run/outer_process.json','run/completion.json')}
    return dict(cases=cases,source_cases=sources,prior_bindings=binding,powers=[2,4,8],control_count=4,
                inherited_costs=dict(prior_outer_seconds=outer['outer_seconds'],
                    prior_constructor_seconds=seal['constructor_seconds'],
                    prior_prepublication_seconds=seal['constructor_and_prepublication_seconds'],
                    earlier_source_envelopes=[p['inherited'] for p in oldpanel['provenance']]))
