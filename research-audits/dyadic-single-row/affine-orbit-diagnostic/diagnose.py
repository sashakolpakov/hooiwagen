"""Post hoc quotient accounting for the five frozen affine-orbit pilots."""
import hashlib
import importlib.util
import json
from collections import Counter, defaultdict
from pathlib import Path
import platform
import subprocess
import sys
from time import monotonic

import flint
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / 'affine-orbit-pilot'
spec = importlib.util.spec_from_file_location('affine_orbit_frozen_pilot', PILOT/'run.py')
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)
LIMIT = 60
INPUT = pilot.INPUT
NAMES = tuple(pilot.IDS)
REFERENCES = [pilot.EXP/'ramified_pullback_truth.json',
              *(pilot.ARCHIVE/'truth'/(key+'.json') for key in NAMES[1:])]


def freeze_record():
    paths = [Path(__file__).resolve(), HERE/'PROTOCOL.md', PILOT/'run.py', PILOT/'protocol.md',
             PILOT/'results.json', PILOT/'comparison.json', PILOT/'frozen.json',
             INPUT, *pilot.DEPS, *REFERENCES]
    assert pilot.read(PILOT/'frozen.json') == pilot.pinned()
    parent_rows = pilot.read(PILOT/'results.json')
    assert [r['id'] for r in parent_rows] == list(NAMES)
    assert all(r['status'] == 'complete' for r in parent_rows)
    return {'kind': 'post hoc comparison with completed selector', 'python': platform.python_version(),
            'flint': flint.__version__, 'seconds_per_case': LIMIT, 'cases': list(NAMES),
            'sha256': {str(p.relative_to(pilot.ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in paths}}


def normalized(obj):
    return json.loads(json.dumps(obj))


def public_stage(case, saved):
    g, j = (fmpz_mat(case[k]) for k in ('G', 'J'))
    n = g.nrows()
    assert n == 32 and set(case) == {'id', 'G', 'J'}
    assert g == g.transpose() and j.transpose()*g*j == g and j**n == -(j**0)
    u = pilot.gram_lll(g)
    raw = [pilot.column(u, i) for i in range(n)]
    q = pilot.energies(g, u)
    anchors = []
    prior = set()
    for i in sorted(range(n), key=lambda h: (q[h], raw[h], h)):
        orbit = pilot.orbit(raw[i], j)
        key = min(orbit + [tuple(-x for x in v) for v in orbit])
        if key in prior:
            continue
        prior.add(key)
        c = pilot.from_columns(orbit)
        ix = len(anchors)
        assert (i+1, q[i], abs(int(c.det()))) == tuple(
            saved['anchors'][ix][k] for k in ('source_column','anchor_energy','orbit_index'))
        anchors.append(c)
        if len(anchors) == 8:
            break
    assert len(anchors) == len(saved['anchors']) == 8
    labels = [f'b{i+1}' for i in range(n)]
    for i in range(n):
        for k in range(i+1, n):
            for sign in (1,-1):
                raw.append(tuple(a+sign*b for a,b in zip(raw[i],raw[k])))
                labels.append(f"b{i+1}{'+' if sign==1 else '-'}b{k+1}")
    targets = pilot.from_columns(raw)
    costs = pilot.energies(g, targets)
    assert len(raw) == n*n == saved['targets_per_anchor']
    assert normalized(pilot.summary(costs,targets,labels)) == saved['raw']
    return g,j,anchors,targets,labels,costs


def reference(name, g, j):
    idx = NAMES.index(name)
    ref = pilot.read(REFERENCES[idx])
    if idx == 0:
        ref = next(x for x in ref['cases'] if x['id'] == name)
    assert ref['id'] == name
    mu = ref['minimum']
    words = ref['minima']
    assert all(len(v) == g.nrows() and all(type(a) is int for a in v) for v in words)
    unique = {tuple(v) for v in words}
    assert len(unique) == len(words) > 0
    matrix = pilot.from_columns(words)
    assert pilot.energies(g,matrix) == [mu]*len(words)
    moves = j*matrix
    assert {pilot.column(moves,k) for k in range(len(words))} == unique
    return mu, unique, matrix


def residue_keys(num, den, vectors):
    im = num*vectors
    return [tuple(int(a)%den for a in row) for row in im.transpose().tolist()]


def case_run(name):
    case = next(x for x in pilot.read(INPUT) if x['id'] == name)
    saved = next(x for x in pilot.read(PILOT/'results.json') if x['id'] == name)
    start = monotonic()
    g,j,anchors,targets,labels,raw_costs = public_stage(case,saved)
    public_seconds = monotonic()-start
    mu, words, minima = reference(name,g,j)
    zero = (0,)*g.nrows()
    covered, nonzero_covered, direct_words, babai_words = (set() for _ in range(4))
    records = []
    for c, old in zip(anchors,saved['anchors']):
        num, den = c.inv().numer_denom()
        den = int(den)
        assert den > 0 and num*c == den*(j**0)
        raw_keys = residue_keys(num,den,targets)
        min_keys = residue_keys(num,den,minima)
        raw_counts = Counter(raw_keys)
        buckets = defaultdict(list)
        for i,k in enumerate(min_keys):
            buckets[k].append(pilot.column(minima,i))
        common = set(buckets).intersection(raw_counts)
        for key in common:
            covered.update(buckets[key])
            if key != zero:
                nonzero_covered.update(buckets[key])
        started = monotonic()
        v = pilot.gram_lll(c.transpose()*g*c)
        stage_lll = monotonic()-started
        z = pilot.babai(g,c*v,targets)
        corrected_keys = residue_keys(num,den,z)
        assert corrected_keys == raw_keys
        costs = pilot.energies(g,z)
        summary = normalized(pilot.summary(costs,z,labels))
        assert all(old[key] == value for key,value in summary.items())
        assert len(costs)-summary['nonzero'] == old['zero']
        assert sum(0<a<b for a,b in zip(costs,raw_costs)) == old['strictly_lower_than_own_target']
        raw_hits = [k for k,q in enumerate(raw_costs) if q==mu]
        bhits = [k for k,q in enumerate(costs) if q==mu]
        assert all(a==0 or a>=mu for a in costs) and min(raw_costs)>=mu
        rho = {pilot.column(targets,k) for k in raw_hits}
        beta = {pilot.column(z,k) for k in bhits}
        assert rho.issubset(words) and beta.issubset(words)
        direct_words.update(rho)
        babai_words.update(beta)
        class_rows = []
        for key in sorted(common):
            class_rows.append({'key':list(key),'signed_reference_words':len(buckets[key]),
                               'raw_targets':raw_counts[key],
                               'babai_optimum_targets':sum(raw_keys[k]==key for k in bhits)})
        rec = {'source_column':old['source_column'],'anchor_energy':old['anchor_energy'],
               'orbit_index':old['orbit_index'],'residue_denominator':den,
               'winning_classes':len(buckets),'distinct_raw_classes':len(raw_counts),
               'represented_winning_classes':len(common),
               'signed_minima_in_represented_classes':sum(len(buckets[k]) for k in common),
               'raw_targets_in_winning_classes':sum(raw_counts[k] for k in common),
               'raw_targets_in_nonzero_winning_classes':sum(raw_counts[k] for k in common if k!=zero),
               'zero_class_reference_minima':len(buckets.get(zero,[])),
               'zero_class_raw_targets':raw_counts[zero],
               'raw_optimum_targets':len(raw_hits),'raw_optimum_distinct_words':len(rho),
               'babai_minimum':old['minimum'],'babai_optimum_targets':len(bhits),
               'babai_optimum_distinct_words':len(beta),'common_class_records':class_rows,
               'orbit_lll_seconds':round(stage_lll,5)}
        records.append(rec)
    return {'id':name,'status':'complete','reference_minimum':mu,'signed_reference_words':len(words),
            'raw_minimum':saved['raw']['minimum'],'selected_minimum':saved['selected']['minimum'],
            'distinct_signed_words_in':{'raw_menu':len(direct_words),'any_represented_class':len(covered),
              'any_nonzero_represented_class':len(nonzero_covered),'any_babai_output':len(babai_words)},
            'anchors':records,'work':{'ambient_gram_lll':1,'anchor_gram_lll':len(anchors),
                'raw_targets':targets.ncols(),'anchor_target_classes':len(anchors)*targets.ncols(),
                'anchor_reference_classes':len(anchors)*len(words),
                'corrected_residue_and_energy_checks':len(anchors)*targets.ncols(),
                'reference_energy_and_rotation_checks':len(words)},
            'public_reconstruction_seconds':round(public_seconds,5)}


def run():
    assert pilot.read(HERE/'freeze.json') == freeze_record()
    assert not (HERE/'results.json').exists()
    out = []
    for name in NAMES:
        start = monotonic()
        try:
            proc = subprocess.run([sys.executable,'-B',__file__,'worker',name],
                                  capture_output=True,text=True,timeout=LIMIT)
            if proc.returncode:
                row = {'id':name,'status':'error','returncode':proc.returncode,'stderr':proc.stderr}
            else:
                row = json.loads(proc.stdout)
        except subprocess.TimeoutExpired:
            row = {'id':name,'status':'timeout','limit_seconds':LIMIT}
        row['wall_seconds'] = round(monotonic()-start,5)
        out.append(row)
        print(name,row['status'],row['wall_seconds'],flush=True)
    pilot.write_once(HERE/'results.json',out)


if __name__ == '__main__':
    if sys.argv[1:] == ['freeze']:
        pilot.write_once(HERE/'freeze.json',freeze_record())
    elif sys.argv[1:] == ['run']:
        run()
    elif len(sys.argv)==3 and sys.argv[1]=='worker' and sys.argv[2] in NAMES:
        print(json.dumps(case_run(sys.argv[2])))
    else:
        raise SystemExit('usage: diagnose.py freeze|run')
