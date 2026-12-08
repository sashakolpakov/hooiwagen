#!/usr/bin/env python3
"""Original-input reconstruction and every-state rational-envelope replay.

No producer imports. First execution belongs to the single sealed panel.
"""
import copy
from fractions import Fraction
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
from flint import fmpz_mat

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'arithmetic-rounded-products'

def read(path):
    return json.loads(path.read_text()) if path.exists() else None

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def publish(path, value):
    tmp = path.with_name(path.name + '.tmp.' + str(os.getpid()))
    with tmp.open('x') as f:
        json.dump(value, f, indent=2); f.write('\n'); f.flush(); os.fsync(f.fileno())
    os.link(tmp, path); tmp.unlink()

def mat(a):
    return fmpz_mat([[int(x) for x in row] for row in a])

def rows(a):
    return [[int(x) for x in row] for row in a.tolist()]

def eye(d):
    return mat([[int(i == j) for j in range(d)] for i in range(d)])

def energy(g, w):
    assert len(w) == len(g) and all(type(x) is int for x in w) and any(w)
    return sum(w[i] * int(g[i][j]) * w[j] for i in range(len(w)) for j in range(len(w)))

def positive(g):
    a = [[Fraction(x) for x in row] for row in g]
    for k in range(len(a)):
        assert a[k][k] > 0
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j] -= a[i][k] * a[k][j] / a[k][k]

def convolution(a, b):
    n = len(a); c = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[(i+j) % n] += x*y*(1 if i+j < n else -1)
    return c

def multiplication(a):
    n = len(a)
    return mat([[a[(i-j) % n] * (1 if i >= j else -1) for j in range(n)] for i in range(n)])

def check_bindings():
    frozen = read(HERE / 'freeze.json')
    for name, digest in frozen['hashes'].items():
        assert sha(HERE / name) == digest, name
    data = read(HERE / 'input.json')
    original = read(OLD / 'panel.json')['cases'][3]
    old = read(OLD / 'run/case_3.json')
    prep = old['result']['preparation']
    assert data['input'] == original and data['U'] == prep['U']
    assert data['source'] == dict(
        input_sha256=sha(OLD / 'panel.json'), case_sha256=sha(OLD / 'run/case_3.json'),
        old_metric_preparation_seconds=prep['seconds'],
        old_full_worker_seconds=read(OLD / 'run/case_3_process.json')['seconds'],
        old_fixture_and_seal_seconds=read(OLD / 'freeze_process.json')['seconds'])
    return data, frozen

def reconstruct(data):
    inp = data['input']; n = inp['n']; d = 2*n
    g, j, u = map(mat, (inp['G'], inp['J'], data['U']))
    # Source rows may use decimal strings; provenance is compared before this
    # local arithmetic conversion and is never rewritten.
    inp = dict(inp, G=rows(g), J=rows(j))
    data = dict(data, input=inp, U=rows(u))
    assert n == 16 and all(a.nrows() == a.ncols() == d for a in (g,j,u))
    assert g == g.transpose() and j.transpose()*g*j == g and j**n == -eye(d)
    positive(inp['G']); assert abs(int(u.det())) == 1
    reduced = rows(u.transpose()*g*u)
    col = min(range(d), key=lambda a: (reduced[a][a], a))
    best = reduced[col][col]; word = [data['U'][i][col] for i in range(d)]
    count = 0; histogram = {}; improvements = []
    for weight in (1,2,3):
        for support in itertools.combinations(range(d), weight):
            for tail in itertools.product((-1,1), repeat=weight-1):
                signs = (1,) + tail; count += 1
                value = sum(signs[a]*signs[b]*reduced[support[a]][support[b]] for a in range(weight) for b in range(weight))
                assert value > 0
                histogram[str(value)] = histogram.get(str(value), 0) + 1
                if value < best:
                    word = [sum(sign*data['U'][i][k] for sign,k in zip(signs,support)) for i in range(d)]
                    assert energy(inp['G'], word) == value
                    best = value; improvements.append(dict(proposal=count,support=list(support),signs=list(signs),energy=value))
    assert count == 20864
    content = math.gcd(*(inp['G'][i][k]*(1 if i == k else 2) for i in range(d) for k in range(i,d)))
    cap = content*((best-1)//content)
    shift = mat([[int(i == k+1)-int(i == 0 and k == n-1) for k in range(n)] for i in range(n)])
    assert rows(j) == [[int(i//n == k//n)*int(shift[i%n,k%n]) for k in range(d)] for i in range(d)]
    Q = math.isqrt(inp['G'][n][n]//2)
    assert Q == 8 and all(inp['G'][n+i][n+k] == 2*Q*Q*int(i == k) for i in range(n) for k in range(n))
    h = []
    for i in range(n):
        row = []
        for k in range(n):
            cross = inp['G'][n+i][k]
            assert cross % Q == 0 and (cross//Q-int(i == k)) % 2 == 0
            row.append((cross//Q-int(i == k))//2)
        h.append(row)
    H = [h[i][0] for i in range(n)]; assert rows(multiplication(H)) == h
    # Independent three-feature construction in the ORIGINAL input chart.
    features = []
    for i in range(n):
        features.append([int(i == k)+int(shift[i,k]) for k in range(n)] + [0]*n)
    for i in range(n):
        features.append([int(i == k)+h[i][k] for k in range(n)] + [Q*int(i == k) for k in range(n)])
    for i in range(n):
        features.append(h[i][:] + [Q*int(i == k) for k in range(n)])
    f = mat(features); assert f.transpose()*f == g
    trials = []
    for length in range(1,n,2):
        a = [int(i < length) for i in range(n)]
        integer = convolution(a,H); v = [x % Q for x in integer]
        degree = max((i for i,x in enumerate(v) if x), default=-1)
        determinant = int(multiplication(a).det())
        trials.append(dict(length=length,determinant=determinant,V=v,V_integer=integer,
                           degree=degree,memory=max(length-1,degree),eligible=abs(determinant)==1))
    chosen = min((t for t in trials if t['eligible']), key=lambda t: (t['memory'],t['length']))
    D = chosen['memory']; X = math.isqrt(2*cap); P = 2*X+1
    assert 0 < cap <= 47 and cap < 2*Q*Q and 1 <= D <= 6 and Q**D*P <= 4980736
    edge = 4*X*X + (X*X+Q*Q)//2
    assert 4*n*edge <= 65535
    return dict(status='UNKNOWN',incumbent=best,witness=word,input_id=inp['id'],n=n,
                proposal_count=count,proposal_histogram=histogram,improvements=improvements,
                source=data['source'],basis_unimodular=True,energy_grid=content,cap=cap,Q=Q,H=H,
                recurrence_trials=trials,selected=chosen,D=D,X=X,P=P,M=Q**D,
                U_coeff=[1]*chosen['length']+[0]*(D+1-chosen['length']),
                V_coeff=chosen['V'][:D+1],ready=True,edge_bound=edge,maximum_potential_bound=4*n*edge)

def check_preparation(data, prep, expected, complete):
    assert prep['source'] == data['source'] and prep['input_id'] == data['input']['id']
    assert energy(data['input']['G'], prep['witness']) == prep['incumbent'] > 0
    if complete:
        for key, value in expected.items():
            assert prep[key] == value, key
        assert prep['seconds'] >= 0
    else:
        assert prep['status'] == 'UNKNOWN' and not prep.get('minimum')
        assert 0 <= prep['proposal_count'] <= expected['proposal_count']

def reject(call):
    try:
        call()
    except (AssertionError, KeyError, ValueError):
        return True
    raise AssertionError('corruption was accepted')

def check_pass(record, exact):
    for key in ('pass','entries','minimum','maximum','eligible_count','minimum_gap','passing','work'):
        assert record[key] == exact[key], key
    assert record['array'] == 'pass_'+str(record['pass'])+'.u16'
    assert record['seconds'] >= 0

def main():
    started = time.perf_counter(); out = Path(sys.argv[1]); destination = out/'independent_results.json'
    assert not destination.exists()
    data, frozen = check_bindings(); summary = read(out/'results.json'); assert summary is not None
    expected = reconstruct(data)
    prep = summary.get('preparation') or summary.get('preparation_checkpoint')
    assert prep is not None
    complete = summary.get('preparation') is not None
    check_preparation(data,prep,expected,complete)
    record = summary.get('record')
    if record is not None:
        assert record['input_sha256'] == sha(HERE/'input.json')
        assert record.get('preparation',prep) == prep
        if 'incumbent' in record:
            assert record['incumbent'] == prep['incumbent'] and record['witness'] == prep['witness']
    paths = sorted(out.glob('pass_*.json'))
    passes = []
    for k,path in enumerate(paths,1):
        assert path.name == f'pass_{k}.json'
        item = read(path); assert item['pass'] == k
        array = out/item['array']; assert array.is_file()
        assert array.stat().st_size == 2*expected['M']*expected['P']
        item['array_sha256'] = sha(array); passes.append(item)
    assert len(passes) <= 4 and passes == summary['passes']
    inventory = [dict(name=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(out.glob('pass_*.u16'))]
    assert inventory == summary['arrays']
    if record is not None:
        for key in ('arrays','passes','backend_checkpoint','backend_error','backend_setup','controls'):
            assert record.get(key) == summary.get(key), key
    cpp = None
    if (out/'config.txt').exists():
        assert complete and prep['ready']
        values = [expected[k] for k in ('n','Q','D','cap','X')] + [4] + expected['U_coeff'] + expected['V_coeff']
        assert list(map(int,(out/'config.txt').read_text().split())) == values
        if record is not None: assert record['config_sha256'] == sha(out/'config.txt')
        compilation = read(out/'compilation.json')
        assert compilation['binaries']['independent_backend'] == sha(out/'independent_backend')
        left = max(0.001,58-(time.perf_counter()-started))
        replay = subprocess.run([str(out/'independent_backend'),str(out/'config.txt'),str(out),str(len(passes)),str(left)],
                                capture_output=True,text=True,timeout=left,check=True)
        cpp = json.loads(replay.stdout); assert cpp['status'] == 'PASS'
        publish(out/'independent_replay.json', cpp)
        if summary.get('controls') is not None: assert summary['controls'] == cpp['controls']
        assert len(cpp['passes']) == len(passes)
        for rec,exact in zip(passes,cpp['passes']): check_pass(rec,exact)
        setup = summary.get('backend_setup')
        if setup is not None:
            assert setup['residue_states'] == expected['M']
            assert setup['boundary_states'] == setup['transition_entries'] == expected['M']*expected['P']
            assert setup['local_cost_entries'] == expected['Q']*expected['P']
    else:
        assert not passes
    passing = any(p['passing'] for p in passes)
    if passing:
        assert passes[-1]['passing'] and not any(p['passing'] for p in passes[:-1])
    if record is not None and 'status' in record:
        assert record['status'] == ('EXACT' if passing else 'UNKNOWN')
        if passing: assert record['minimum'] == expected['incumbent']
        else: assert 'minimum' not in record
    checkpoint = summary.get('backend_checkpoint')
    if checkpoint is not None:
        assert 0 <= checkpoint['completed_passes'] <= len(passes)
        assert checkpoint['status'] != 'CERTIFIED' or passing
        work = checkpoint['work']; states = work['state_updates']
        assert 0 <= states <= expected['n']*expected['M']
        anchored = max(0, states-(expected['n']-1)*expected['M'])
        assert work['value_queries'] == states*expected['P']
        assert work['completed_layers'] == states//expected['M']
        assert work['offered_parabolas'] == (states-anchored)*expected['P']+anchored*expected['X']
        assert 0 <= work['hull_removals'] <= work['offered_parabolas']-states
    bad = copy.deepcopy(prep); bad['incumbent'] += 1
    corruption = [reject(lambda: check_preparation(data,bad,expected,complete))]
    if complete:
        wrong = copy.deepcopy(prep); wrong['V_coeff'][0] += 1
        corruption.append(reject(lambda: check_preparation(data,wrong,expected,True)))
    else:
        wrong = copy.deepcopy(prep); wrong['proposal_count'] = expected['proposal_count']+1
        corruption.append(reject(lambda: check_preparation(data,wrong,expected,False)))
    if passes:
        wrong = copy.deepcopy(passes[0]); wrong['minimum_gap'] = -1234567
        corruption.append(reject(lambda: check_pass(wrong,cpp['passes'][0])))
    else:
        wrong = copy.deepcopy(prep); wrong['input_id'] = 'corrupt'
        corruption.append(reject(lambda: check_preparation(data,wrong,expected,complete)))
    successful = bool(record and record.get('process_status') == 'PASS' and not summary['worker']['timed_out'])
    report = dict(status='PASS' if successful else 'PARTIAL',result_status='EXACT' if passing else 'UNKNOWN',
                  minimum=expected['incumbent'] if passing else None,incumbent=prep['incumbent'],
                  proposal_checks=expected['proposal_count'],recurrence_checks=len(expected['recurrence_trials']),
                  completed_passes=len(passes),compared_potential_entries=sum(p['entries'] for p in passes),
                  passing_certificate=passing,corruptions_rejected=sum(corruption),
                  arrays=inventory,results_sha256=sha(out/'results.json'),freeze_sha256=sha(HERE/'freeze.json'),
                  source_hashes=frozen['hashes'],seconds=time.perf_counter()-started,
                  scope='Exact input reconstruction and every-state replay; a declined Bellman certificate is not an SVP exclusion.')
    publish(destination,report)
    print(json.dumps({k:report[k] for k in ('status','result_status','completed_passes','corruptions_rejected','seconds')}))

if __name__ == '__main__':
    main()
