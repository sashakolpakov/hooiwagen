import json
from pathlib import Path
from time import perf_counter
from flint import fmpq as Q, fmpq_mat as Mat
from backend import validate, hermitian, kernel, real_norm
from fixtures import build

HERE = Path(__file__).resolve().parent


def main():
    started = perf_counter()
    folder = HERE/'run'
    folder.mkdir()
    fixtures = build()
    (folder/'fixtures.json').write_text(json.dumps(fixtures,sort_keys=True)+'\n')
    assert real_norm([Q(0),Q(1),Q(0),Q(-1)]) == -2
    assert real_norm([Q(0)]*4) == 0
    assert real_norm([Q(1),Q(0),Q(0),Q(0)]) == 1
    summaries = []
    with (folder/'kernels.jsonl').open('x') as output:
        for fixture in fixtures:
            case_started = perf_counter()
            g,j = validate(fixture)
            n = fixture['n']
            u,v = [Mat([[a] for a in fixture[key]]) for key in ['u','v']]
            h = hermitian(g,j,u,u,n)
            columns, vector = [], u
            for _ in range(n):
                columns.append([vector[a,0] for a in range(g.nrows())])
                vector = j*vector
            orbit = Mat([[columns[b][a] for b in range(n)] for a in range(g.nrows())])
            norm = real_norm(h)
            assert norm > 0 and norm*norm == (orbit.transpose()*g*orbit).det()
            for name,left,right,lam in [('self',u,u,'1'),('cross',u,v,'1'),('cross-rational',u,v,'3/2')]:
                start = perf_counter()
                record = dict(fixture=fixture['name'],kind=name,lambda_value=lam,
                              **kernel(g,j,left,right,n,lam))
                record['kernel_seconds'] = perf_counter()-start
                output.write(json.dumps(record,sort_keys=True)+'\n')
                output.flush()
            summaries.append(dict(fixture=fixture['name'],half_norm=str(norm),
                                  energy=str(h[0]),seconds=perf_counter()-case_started))
    # Independent checks are included in the same aggregate process cap.
    from check import check_saved
    checks = check_saved(folder)
    summary = dict(status='PASS',fixtures=len(fixtures),kernels=3*len(fixtures),
                   fixture_summaries=summaries,independent=checks,
                   negative_norm_control=True,zero_norm_control=True,
                   worker_seconds=perf_counter()-started)
    (folder/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k != 'fixture_summaries'},sort_keys=True))


if __name__ == '__main__':
    main()
