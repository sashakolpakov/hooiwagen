"""Copy only original G,J,n and the verified input-derived U."""
import hashlib,json
from pathlib import Path
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'arithmetic-rounded-products'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build():
    oldpanel=json.loads((OLD/'panel.json').read_text());cases=[]
    for i,original in enumerate(oldpanel['cases']):
        source=OLD/f'run/case_{i}.json';record=json.loads(source.read_text());r=record['result'];assert record['process_status']=='PASS'
        process=json.loads((OLD/f'run/case_{i}_process.json').read_text())
        stripped={key:original[key] for key in ('id','n','G','J')}
        cases.append(dict(id=original['id'],input=stripped,U=r['preparation']['U'],source=dict(
            input_panel_sha256=sha(OLD/'panel.json'),case_sha256=sha(source),case_path=str(source.relative_to(HERE.parent)),
            old_metric_preparation_seconds=r['preparation']['seconds'],old_worker_process_seconds=process['seconds'],
            old_lll_complete=r['preparation']['lll_complete'],old_unimodular_verified=r['preparation']['unimodular_verified'])))
    return dict(cases=cases,inherited_fixture_and_seal_seconds=json.loads((OLD/'freeze_process.json').read_text())['seconds'],
        inherited_cost_scope='Reused metric-preparation cost is separately charged. Full old-worker cost is an optional conservative envelope containing it; never add both. No old main is rerun.')
