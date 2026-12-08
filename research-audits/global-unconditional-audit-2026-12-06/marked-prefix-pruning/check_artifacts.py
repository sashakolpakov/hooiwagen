"""Independent output checks; no pruning backend import or optimizer call."""
from functools import reduce
from hashlib import sha256
import json
from math import gcd,prod
from pathlib import Path
import sys
from flint import fmpz_mat

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
OUT=HERE/'run'
panel=json.loads((HERE/'panel.json').read_text())
report=json.loads((OUT/'results.json').read_text())
freeze=json.loads((HERE/'freeze.json').read_text())
for name,digest in freeze['sha256'].items():
    assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name

def energy(g,v):
    return sum(v[i]*g[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))

checked=0;completed=0;smith_checks=[];work_identity_checks=0
for fixture,case in zip(panel,report['cases']):
    assert fixture['name']==case['name']
    path=OUT/fixture['name']/'setup/prepared.json'
    if path.exists():
        prepared=json.loads(path.read_text());g=fmpz_mat(fixture['gram'])
        independent=g.snf()
        invariants=sorted(abs(int(independent[i,i])) for i in range(len(fixture['gram'])))
        assert invariants==prepared['metadata'][6]
        n=fixture['degree']
        if n:assert prod(invariants[:n])==prepared['metadata'][1]
        h=prepared['gram'];d=len(h)
        content=reduce(gcd,[h[i][i] for i in range(d)]+[2*h[i][j] for i in range(d) for j in range(i)])
        assert content==prepared['metadata'][4]
        smith_checks.append({'name':fixture['name'],'independent_flint_snf_matches':True})
    for result in case['modes']:
        if 'witness' not in result:continue
        v=result['witness'];best=result['incumbent']
        assert len(v)==len(fixture['gram']) and any(v) and all(type(x) is int for x in v)
        assert type(best) is int and energy(fixture['gram'],v)==best
        assert best>=fixture['reference_minimum'];checked+=1
        if result['status']=='complete':
            assert result['minimum']==fixture['reference_minimum'];completed+=1
        if result['counter_scope']=='all executed search work':
            c=result['counts']
            assert c['incumbent_improvements']==c['checkpoint_publications']
            assert c['child_calls']<=c['candidate_attempts']
            assert c['attempted_node_entries']==c['child_calls']+int(not result['globally_certified'] or c['child_calls']>0)
            work_identity_checks+=1

for result in report['budget_checks']:
    assert energy(panel[0]['gram'],result['witness'])==result['incumbent']
    assert result['incumbent']>=panel[0]['reference_minimum'];checked+=1
    if result['status']=='complete':assert result['minimum']==panel[0]['reference_minimum']
assert len(report['budget_checks'])==36
assert any(r['counts']['incumbent_improvements'] for r in report['budget_checks'])
assert any(r['status']=='incomplete' and r['incumbent']<r['initial_bound'] for r in report['budget_checks'])
ordinary=report['cases'][0]
assert ordinary['modes'][2]['counts']['prefix_cap_tightenings']>0
assert ordinary['modes'][2]['counts']['prefix_grid_rejects']>0

rank_controls=[]
for left,right,delta in ((1,100,1),(2,6,16)):
    diag=[left]*4+[right]*4
    g=fmpz_mat([[diag[i]*int(i==j) for j in range(8)] for i in range(8)])
    sn=g.snf();invariants=sorted(abs(int(sn[i,i])) for i in range(8))
    assert prod(invariants[:4])==delta and left**4>=delta
    assert left**4<int(g.det())
    rank_controls.append({'diagonal_blocks':[left,right],'delta_4':delta,
                          'gram_determinant':int(g.det()),'witness_energy':left,
                          'full_determinant_floor_would_be_false':True})
tiny=json.loads((HERE/'independent_tiny_results.json').read_text())
assert tiny['status']=='PASS'
record={'status':'PASS','original_gram_witnesses_checked':checked,
        'complete_main_minima_checked':completed,'smith_checks':smith_checks,
        'all_rank_controls':rank_controls,'counter_identity_checks':work_identity_checks,
        'tiny_independent_status':tiny['status'],'budget_checks':len(report['budget_checks']),
        'imports_pruning_backend':False}
with (HERE/'artifact_verification.json').open('x') as handle:
    json.dump(record,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps({'status':'PASS','witnesses':checked,'complete_main':completed}))
