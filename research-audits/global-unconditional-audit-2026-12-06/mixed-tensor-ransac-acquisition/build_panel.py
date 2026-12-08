"""Copy only certified arithmetic preprocessing, never old relation outputs."""
import hashlib,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/'normalized-norm-relation-acquisition'

def build():
    start=time.monotonic();source=json.loads((OLD/'run/results.json').read_text())
    checked=json.loads((OLD/'run/independent_results.json').read_text())
    assert checked['verification']=='PASS'
    assert checked['result_sha256']==hashlib.sha256((OLD/'run/results.json').read_bytes()).hexdigest()
    cases=[];costs=[]
    for item in source['cases']:
        assert item['record']['status']=='completed'
        old=item['record']['result'];absolute=old['absolute']['result'];relative=old['relative']['result']
        cases.append(dict(id=item['id'],original_input=old['original_input'],normalized_input=old['normalized_input'],
            transport=old['normalization']['column_basis'],inverse_transport=old['normalization']['inverse_basis'],
            chart=absolute['chart'],chart_inverse=absolute['chart_inverse'],inverse_hermitian=absolute['inverse_hermitian'],
            columns=relative['columns'],monomials=relative['monomials'],multipliers=relative['multipliers']))
        costs.append(dict(id=item['id'],inherited_case_process_seconds=item['process']['seconds']))
    panel=dict(format='mixed-tensor-ransac-acquisition-v1',cases=cases)
    with (ROOT/'panel.json').open('x') as out:json.dump(panel,out,indent=2);out.write('\n')
    provenance=dict(source_results_sha256=hashlib.sha256((OLD/'run/results.json').read_bytes()).hexdigest(),
        source_checker_sha256=hashlib.sha256((OLD/'run/independent_results.json').read_bytes()).hexdigest(),
        source_freeze_sha256=hashlib.sha256((OLD/'freeze.json').read_bytes()).hexdigest(),
        inherited_preprocessing=costs,construction_seconds=time.monotonic()-start)
    with (ROOT/'provenance.json').open('x') as out:json.dump(provenance,out,indent=2);out.write('\n')

if __name__=='__main__':build()
