"""Frozen invariant metrics and independent exhaustive first-shell enumeration.

Run python3 experiments/acquisition_corpus.py --output PATH to save all ties.
Uses SymPy and PARI/GP. Merely calling cases() does not read any ground truth.
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from time import perf_counter

from sympy import Matrix, eye


HERE = Path(__file__).resolve().parent
DEGREE = 32
SEEDS = (0, 1, 2, 3)
TAG = 'dyadic-lower-field-holdout-v1'
NODE_LIMIT = 5_000_000


def _integer_rows(matrix):
    if any(not entry.is_Integer for entry in matrix):
        raise ValueError('expected integral matrix')
    return [[int(value) for value in row] for row in matrix.tolist()]


def _negacyclic(coefficients):
    n = len(coefficients)
    return Matrix(n, n, lambda i, j: coefficients[(i-j) % n] * (1 if i >= j else -1))


def _fresh_filter(seed, row):
    def coefficient(site):
        encoded = f'{TAG}|{seed}|{row}|{site}'.encode('ascii')
        return hashlib.sha256(encoded).digest()[0] % 3 - 1
    return _negacyclic([coefficient(site) for site in range(DEGREE)])


def cases():
    """Return ten public inputs without reading any optimum or shell fixture."""
    n = DEGREE
    identity = eye(n)
    scalar = _negacyclic([0, 1] + [0] * (n-2))
    raw = json.loads((HERE / 'nonfree_input.json').read_text())
    base = Matrix(raw['coefficient_basis_numerator'])
    denominator = raw['basis_denominator']
    charts = {'nonfree': (base, denominator), 'free': (identity, 1)}
    actions = {name: b.inv() * scalar * b for name, (b, _) in charts.items()}

    def case(label, module, weight):
        b, den = charts[module]
        action = actions[module]
        gram = b.T * weight * b / den**2
        assert action.T * gram * action == gram
        return {'id': label, 'gram': _integer_rows(gram), 'action': _integer_rows(action),
                'physical_basis_numerator': _integer_rows(b), 'physical_basis_denominator': den}

    result = [case('order17-base', 'nonfree', identity)]
    h19 = identity.copy()
    for exponent, sign in ((4, 1), (8, -1), (10, 1), (12, 1)):
        f = identity + sign * scalar**exponent
        h19 += f.T * f
    result.append(case('order17-failed-sampler', 'nonfree', h19))
    for seed in SEEDS:
        weight = identity.copy()
        for row in (0, 1):
            f = _fresh_filter(seed, row)
            weight += f.T * f
        for module in charts:
            result.append(case(f'fresh-{module}-{seed}', module, weight))
    return result


# The real-valued heuristic only proposes a finite cap via an integral witness.
# The verified congruence, LDL identity and integer square roots certify the ball.
_GP = r'''
visit(level,slack)={
  nodes++;if(nodes>limit,error("node budget exhausted"));
  if(level==0,if(v!=0,listput(hits,Vec(U*v)));return());
  my(off=sum(j=level+1,n,T[level,j]*v[j]));
  my(b=denominator(off),a=numerator(off),r=sqrtint(floor(slack*b^2/T[level,level])));
  for(k=ceil((-r-a)/b),floor((r-a)/b),v[level]=k;visit(level-1,slack-T[level,level]*(k+off)^2));
};
run()={
  n=matsize(G)[1];U=qflllgram(G);if(abs(matdet(U))!=1,error("reduction"));
  my(H=U~*G*U);T=qfgaussred(H);
  my(A=matrix(n,n,i,j,if(i==j,1,if(i<j,T[i,j],0))),D=matdiagonal(vector(n,i,T[i,i])));
  if(vecmin(vector(n,i,D[i,i]))<=0 || A~*D*A!=H,error("LDL"));
  my(w=iferr(qfminim(H,,1,2)[3][,1],e,matid(n)[,1]));
  if(w==0 || denominator(w)!=1,error("upper witness"));
  my(cap=w~*H*w);v=vector(n)~;nodes=0;hits=List();visit(n,cap);
  my(q=vector(#hits,i,hits[i]*G*hits[i]~),m=vecmin(q));
  print([m,nodes,cap,select(i->i[1]==m,vector(#hits,i,[q[i],hits[i]]))]);
};
run();
'''


def solve_truth(case, node_limit=NODE_LIMIT, timeout=150):
    """Certify all minima using rational branch-and-bound in the original metric."""
    gram = case['gram']
    matrix = '[' + ';'.join(','.join(map(str, row)) for row in gram) + ']'
    program = f'default(realprecision,100);G={matrix};limit={int(node_limit)};\n' + _GP
    started = perf_counter()
    proc = subprocess.run(['gp', '-q', '-f'], input=program, capture_output=True,
                          text=True, timeout=timeout)
    if proc.returncode or proc.stderr or not proc.stdout.strip():
        raise RuntimeError(proc.stderr[-700:] or 'PARI/GP returned no answer')
    minimum, nodes, cap, records = json.loads(proc.stdout)
    minima = [tuple(v) for _, v in records]
    if not minima or len(set(minima)) != len(minima):
        raise ValueError('empty or duplicated first shell')
    return {'minimum': minimum, 'minima': sorted(minima), 'enumeration_nodes': nodes,
            'witness_upper_bound': cap, 'elapsed_seconds': perf_counter()-started}


def shell_diagnostics(case, minima):
    """Count whole signed-rotation orbits by *physical* coefficient length."""
    from collections import Counter
    b, den = case['physical_basis_numerator'], case['physical_basis_denominator']
    by_q0 = Counter()
    for v in minima:
        physical = [sum(a*x for a, x in zip(row, v)) for row in b]
        num = sum(x*x for x in physical)
        q0, rem = divmod(num, den**2)
        assert rem == 0
        by_q0[q0] += 1
    n = len(b)
    for count in by_q0.values():
        assert count % (2*n) == 0
    base_energy = 1 if den == 1 else 3
    return {'q0_word_counts': dict(sorted(by_q0.items())),
            'q0_orbit_counts': {q: k//(2*n) for q, k in sorted(by_q0.items())},
            'orbits_outside_canonical_first_shell': sum(k for q,k in by_q0.items()
                                                       if q != base_energy)//(2*n)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='write the complete ties')
    args = parser.parse_args()
    rows = []
    for case in cases():
        try:
            row = solve_truth(case)
            row.update(shell_diagnostics(case, row['minima']))
            print(case['id'], row['minimum'], len(row['minima']), row['enumeration_nodes'],
                  row['q0_orbit_counts'], flush=True)
        except (RuntimeError, subprocess.TimeoutExpired) as exc:
            row = {'censored': str(exc)}
            print(case['id'], row, flush=True)
        rows.append({'id': case['id'], **row})
    if args.output:
        args.output.write_text(json.dumps(rows) + '\n')


if __name__ == '__main__':
    main()
