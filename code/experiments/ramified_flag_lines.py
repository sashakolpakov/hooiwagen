"""Retrospective exact quartic-line search on the eight saved ramified holdouts.

The selector reads public G,J only. All 32 columns on each of the 32 ramified
layers contribute a rational Q(zeta_8)-line. Saturation and the metric both use
the original parent lattice. Reference data are loaded after all cases finish.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from math import inf, isqrt
from pathlib import Path

from flint import fmpz_mat

from exact_svp import enumerate_minimum
from lower_field_acquisition import (eye, field_degree, int_rows, lll_basis,
                                     rational_span, saturated_basis, vector)


HERE = Path(__file__).resolve().parent
N = 32
M = 4


def exact_child(gram):
    transform = fmpz_mat(lll_basis(int_rows(gram)))
    reduced = transform.transpose()*gram*transform
    bound = int(min(reduced[i,i] for i in range(M)))
    energy,words,nodes = enumerate_minimum(int_rows(reduced),bound,node_limit=inf)
    return energy,[transform*fmpz_mat(M,1,w) for w in words],nodes


def select(case):
    G,J = (fmpz_mat(case[k]) for k in ('G','J'))
    if G.nrows()!=N or field_degree(J)!=N or J.transpose()*G*J!=G:
        raise ValueError('Expected a degree-32 invariant rank-one input')
    step,root = eye(N)-J,J**(N//M)
    layer = eye(N)
    distinct = {}
    for j in range(N):
        if abs(layer.det())!=2**j:
            raise ArithmeticError('Incorrect ramified layer')
        U = fmpz_mat(lll_basis(int_rows(layer.transpose()*G*layer)))
        original = layer*U
        powers = [original]
        for _ in range(1,M):
            powers.append(root*powers[-1])
        energies = original.transpose()*G*original
        cross = original.transpose()*G*powers[1]
        for i in range(N):
            sig = rational_span([[int(V[t,i]) for t in range(N)] for V in powers])
            if sig[0]!=M:
                raise ArithmeticError('Wrong line dimension')
            distinct.setdefault(sig,[]).append((j,i,int(energies[i,i]),int(cross[i,i])))
        layer = (step*layer).transpose().hnf().transpose()
    if layer!=2*eye(N) or sum(map(len,distinct.values()))!=N*N:
        raise ArithmeticError('Incomplete flag menu')

    best = None
    shell = set()
    winning = []
    hist = Counter()
    nodes = 0
    for sig,occ in distinct.items():
        S = saturated_basis(sig,N)
        gram = S.transpose()*G*S
        val,coords,visited = exact_child(gram)
        hist[val] += 1
        nodes += visited
        if best is None or val<best:
            best,shell,winning = val,set(),[]
        if val==best:
            det = int(gram.det())
            rootdet = isqrt(det)
            if rootdet*rootdet!=det:
                raise ArithmeticError('Expected square quartic Gram determinant')
            words = {vector(S*w) for w in coords}
            if len(words)!=len(coords) or shell.intersection(words):
                raise ArithmeticError('Distinct field lines must meet only at zero')
            shell.update(words)
            winning.append((occ,rootdet))

    # For winning lines, separate raw LLL vectors, integral quartic combinations
    # of one vector, and saturation. The quartic orbit Gram has diagonal a,
    # adjacent entries t (with a negative wrap), and zero opposite entries.
    integral = {}
    raw_best = min(a for occ in distinct.values() for _,_,a,_ in occ)
    via_raw = via_orbit = primitive = win_occ = extra_nodes = 0
    win_layers = set()
    least_unsat = None
    for occ,rootdet in winning:
        for j,_,a,t in occ:
            win_occ += 1
            win_layers.add(j)
            via_raw += a==best
            t = abs(t)
            num = a*a-2*t*t
            if num<=0 or num%rootdet:
                raise ArithmeticError('Quartic orbit index is not integral')
            primitive += num==rootdet
            key = a,t
            if key not in integral:
                child = fmpz_mat([[a,t,0,-t],[t,a,t,0],[0,t,a,t],[-t,0,t,a]])
                val,_,visited = exact_child(child)
                integral[key] = val
                extra_nodes += visited
            val = integral[key]
            via_orbit += val==best
            least_unsat = val if least_unsat is None else min(least_unsat,val)

    witness = min(shell)
    for w in shell:
        v = fmpz_mat(N,1,w)
        if (v.transpose()*G*v)[0,0]!=best:
            raise ArithmeticError('Incorrect original energy')
    record = dict(id=case['id'],attempts=N*N,distinct_lines=len(distinct),
                  child_nodes=nodes,raw_best=raw_best,best=best,
                  winning_lines=len(winning),winning_columns=win_occ,
                  winning_layers=sorted(win_layers),selected_shell=len(shell),
                  winning_raw_columns=via_raw,winning_integral_orbits=via_orbit,
                  winning_primitive_orbits=primitive,least_unsaturated_on_winners=least_unsat,
                  diagnostic_child_nodes=extra_nodes,diagnostic_gram_types=len(integral),
                  witness=witness,distinct_line_minima=dict(sorted(hist.items())))
    return record,shell


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--output',type=Path,default=HERE/'ramified_flag_lines.json')
    args = parser.parse_args()
    input_bytes = (HERE/'ramified_flag_holdout_inputs.json').read_bytes()
    cases = json.loads(input_bytes)
    if [c['id'] for c in cases]!=[f'fresh-nonfree-{i}' for i in range(4,12)]:
        raise ValueError('Unexpected holdout corpus')
    if args.jobs==1:
        results = list(map(select,cases))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as workers:
            results = list(workers.map(select,cases))
    truth_bytes = (HERE/'ramified_flag_holdout_truth.json').read_bytes()
    truth = {c['id']:c for c in json.loads(truth_bytes)}
    records = []
    for record,shell in results:
        ref = truth[record['id']]
        gold = set(map(tuple,ref['minima']))
        matched = len(gold & shell)
        if record['best']<ref['minimum'] or matched!=(len(shell) if record['best']==ref['minimum'] else 0):
            raise ArithmeticError('Reference and exact restricted shell disagree')
        record.update(reference_minimum=ref['minimum'],reference_shell=len(gold),
                      reference_vectors_recovered=matched)
        records.append(record)
        print(record['id'],record['raw_best'],record['best'],ref['minimum'],
              record['distinct_lines'],record['winning_lines'],matched,flush=True)
    totals = {k:sum(c[k] for c in records) for k in
              ('attempts','distinct_lines','child_nodes','diagnostic_child_nodes',
               'winning_lines','reference_vectors_recovered')}
    totals['raw_hits'] = sum(c['raw_best']==c['reference_minimum'] for c in records)
    totals['saturated_hits'] = sum(c['best']==c['reference_minimum'] for c in records)
    print(totals,flush=True)
    report = dict(status='retrospective',method='all ramified-layer LLL columns; quartic lines saturated in original parent',
                  input_sha256=sha256(input_bytes).hexdigest(),truth_sha256=sha256(truth_bytes).hexdigest(),
                  cases=records,totals=totals)
    args.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
