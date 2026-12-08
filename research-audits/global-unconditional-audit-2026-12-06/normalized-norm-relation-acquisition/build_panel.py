"""Copy authoritative inputs and bind saved comparison data; no optimizer."""
import hashlib,json
from pathlib import Path
import time
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'dual-gram-relation-acquisition'


def build():
    start=time.monotonic()
    source=json.loads((OLD/'panel.json').read_text())
    old_results=json.loads((OLD/'run/results.json').read_text())
    old_check=json.loads((OLD/'run/independent_results_v2.json').read_text())
    assert old_check['verification']=='PASS'
    assert old_check['result_sha256']==hashlib.sha256((OLD/'run/results.json').read_bytes()).hexdigest()
    panel=dict(format='normalized-norm-relation-acquisition-v1',cases=source['cases'])
    raw=json.dumps(panel,indent=2)+'\n'
    with (ROOT/'panel.json').open('x') as out:out.write(raw)
    provenance=dict(panel_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        source_panel_sha256=hashlib.sha256((OLD/'panel.json').read_bytes()).hexdigest(),
        source_results_sha256=hashlib.sha256((OLD/'run/results.json').read_bytes()).hexdigest(),
        source_check_sha256=hashlib.sha256((OLD/'run/independent_results_v2.json').read_bytes()).hexdigest(),
        original_comparison=[dict(id=c['id'],relation_counts={k:v['relation_count'] for k,v in c['record']['result']['modes'].items()}) for c in old_results['cases']],
        construction_seconds=time.monotonic()-start)
    with (ROOT/'provenance.json').open('x') as out:json.dump(provenance,out,indent=2);out.write('\n')


if __name__=='__main__':build()
