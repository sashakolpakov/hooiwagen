"""Independent nullspace exclusions and exact GP child-ball check.

This is a post-selection audit, not an acquisition rule. No frozen file is edited.
"""
import hashlib
import json
from pathlib import Path
import subprocess
from collections import Counter

from flint import fmpz_mat
from lower_field_acquisition import field_degree, rational_span, saturated_basis
from ramified_pullback_acquisition import verify

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def audit():
    _, frozen = verify()
    inputs = {x['id']: x for x in read('ramified_pullback_inputs.json')}
    selected = read('ramified_pullback_selector.json')['cases']
    truth = {x['id']: x for x in read('ramified_pullback_truth.json')['cases']}
    counts = Counter()
    failures = []
    fresh_forms = []
    for case in selected:
        name = case['id']
        g, j = (fmpz_mat(inputs[name][key]) for key in ('G', 'J'))
        d, n = g.nrows(), field_degree(j)
        mu = truth[name]['minimum']
        assert len(case['attempts']) == 2 * n * d
        assert all(x['status'] == 'complete' for x in case['levels'])
        assert all(x['status'] == 'complete' for x in case['lines'])
        counts['proposals'] += len(case['attempts'])
        counts['children'] += len(case['lines'])
        counts['nodes'] += case['nodes']
        counts['minimum_containing_children'] += sum(x['energy'] == mu for x in case['lines'])
        counts['unsuccessful_nodes'] += sum(x['nodes'] for x in case['lines'] if x['energy'] != mu)
        if min(x['energy'] for x in case['lines']) == mu:
            continue
        gold = fmpz_mat(truth[name]['minima'])
        assert all((gold * g * gold.transpose())[i, i] == mu for i in range(gold.nrows()))
        quarter = j ** (n // 4)
        checked = 0
        for line in case['lines']:
            word = fmpz_mat(d, 1, line['generator'])
            rows = []
            for _ in range(4):
                rows.append([int(word[i, 0]) for i in range(d)])
                word = quarter * word
            span = fmpz_mat(rows)
            kernel, nullity = span.nullspace()
            assert span.rank() == 4 and kernel.rank() == nullity == d - 4
            assert span * kernel == fmpz_mat(4, d)
            values = gold * kernel
            assert all(any(values[i, k] for k in range(d)) for i in range(gold.nrows()))
            checked += 1
            if name == 'pullback-nonfree-4':
                basis = saturated_basis(rational_span(rows), d)
                child = basis.transpose() * g * basis
                fresh_forms.append('[' + ';'.join(','.join(str(child[i, k]) for k in range(4))
                                                 for i in range(4)) + ']')
        failures.append({'id': name, 'minimum': mu, 'shell_size': gold.nrows(),
                         'annihilator_exclusions': checked,
                         'least_reported_child_energy': min(x['energy'] for x in case['lines'])})

    # Independently enumerate each fresh failure's saturated child through 73,
    # using exact rational LDL and integer endpoints in PARI/GP.
    program = r'''
visit(k,slack)={
 nodes++; if(k==0,if(v!=0,hits++);return());
 my(off=sum(j=k+1,4,T[k,j]*v[j]),b=denominator(off),a=numerator(off));
 my(rad=sqrtint(floor(slack*b^2/T[k,k])));
 for(z=ceil((-rad-a)/b),floor((rad-a)/b),v[k]=z;visit(k-1,slack-T[k,k]*(z+off)^2));
};
run()={
 my(total=0);
 for(index=1,#forms,
  my(G=forms[index],U=qflllgram(G));
  if(abs(matdet(U))!=1,error("nonunimodular reduction"));
  my(H=U~*G*U);T=qfgaussred(H);
  my(A=matrix(4,4,i,j,if(i==j,1,if(i<j,T[i,j],0))),D=matdiagonal(vector(4,i,T[i,i])));
  if(vecmin(vector(4,i,D[i,i]))<=0 || A~*D*A!=H,error("LDL identity"));
  nodes=0;hits=0;v=vector(4)~;visit(4,73);
  if(hits,error("unexpected nonzero child word below 74"));
  total+=nodes;
 );print([#forms,total]);
};
run();
'''
    proc = subprocess.run(['gp', '-q', '-f'],
                          input='forms=[' + ','.join(fresh_forms) + '];\n' + program,
                          text=True, capture_output=True, timeout=180)
    if proc.returncode or proc.stderr:
        raise RuntimeError(proc.stderr[-1500:])
    checked, nodes = json.loads(proc.stdout)
    assert checked == 1922
    counts['unsuccessful_children'] = counts['children'] - counts['minimum_containing_children']
    report = {'status': 'PASS', 'manifest_sha256': frozen, 'totals': dict(counts),
              'failures': failures, 'fresh_child_gp_check': {'cap': 73, 'children': checked,
              'nodes': nodes, 'nonzero_words': 0},
              'inputs_sha256': {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                               for name in ('ramified_pullback_inputs.json', 'ramified_pullback_selector.json',
                                            'ramified_pullback_truth.json')}}
    return report


if __name__ == '__main__':
    result = audit()
    (HERE / 'ramified_pullback_independent_audit.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
