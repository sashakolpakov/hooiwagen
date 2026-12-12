"""Check the real-field condition separately from the frozen norm verifier."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
source = HERE/'frozen_run/gp.stdout'
rows = []
for line in source.read_text().splitlines():
    if not line.startswith('FIELD '):
        continue
    name,target,coordinates = json.loads(line[6:])
    vectors = [list(map(Fraction,v)) for v in coordinates]
    assert len(vectors) == 4 and all(len(v) == 8 for v in vectors)
    for v in vectors:
        conjugate = [v[0]]+[-v[8-j] for j in range(1,8)]
        assert v == conjugate
        if name == 'large_rational':
            assert all(x == 0 for x in v[1:])
    rows.append(dict(label=name,real_field_coordinate_checks=4,
                     rational_coordinates_required=(name=='large_rational')))
assert sorted(r['label'] for r in rows) == ['large_rational','nonrational_quartic']
output = HERE/'independent_real_results.json'
assert not output.exists()
result = dict(status='PASS',records=rows,
              source_sha256=sha256(source.read_bytes()).hexdigest(),
              checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
              solver_or_norm_verifier_rerun=False)
output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
print(json.dumps({'status':'PASS','real_coordinates_checked':8}))
