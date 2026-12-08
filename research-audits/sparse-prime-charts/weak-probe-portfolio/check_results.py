"""Independent exact re-scoring of saved public-coordinate winners and accounting."""
import gzip
import hashlib
import json
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
inputs = {x['id']: x for x in json.loads((HERE / 'inputs.json').read_text())}
results = json.loads((HERE / 'results.json').read_text())
rows = []
for result in results:
    name = result['id']
    raw = gzip.decompress((HERE / (name + '.gp.gz')).read_bytes())
    assert inputs[name]['public_sha256'] == hashlib.sha256(raw).hexdigest()
    grams, action = [line.split('=', 1)[1][1:-2] for line in raw.decode().splitlines()]
    def as_matrix(s):
        return fmpz_mat([list(map(int,row.split(','))) for row in s.split(';')])
    G, J = as_matrix(grams), as_matrix(action)
    n = G.nrows()
    assert G.det() == 1 and J.transpose() * G * J == G
    verified = 0
    for branch in ['best_column','best_pair']:
        winner = result[branch]
        if winner is None:
            continue
        v = fmpz_mat(n,1,winner['word'])
        assert (v.transpose()*G*v)[0,0] == winner['q'] >= 3
        verified += 1
    levels = result['levels']
    assert len(levels)*n == result['columns_priced'] and len(levels)*n*(n-1) == result['signed_pairs_priced']
    rows.append(dict(id=name,status=result['status'],seconds=result['seconds'],
                     marked_reductions=len(result['started']),completed_reductions=len(result['reduced']),
                     LLL_seconds=sum(t for j,t in result['reduced'])/1000,priced_levels=len(levels),
                     baseline=levels[0][1:3] if levels else [],best=[[result[b]['q'],result[b]['level']] if result[b] else [] for b in ['best_column','best_pair']],
                     costs=[result['columns_priced'],result['signed_pairs_priced']],
                     counts_loose_tight_exact=[[sum(row[k] for row in levels),sum(row[k+1] for row in levels)] for k in (3,5,7)],
                     public_input_integer_bits=[max(abs(int(x)).bit_length() for x in M.entries()) for M in (G,J)],
                     winners_checked=verified))
print(json.dumps(rows,indent=2))
