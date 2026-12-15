"""Compare exact closed-ball counts from fplll and the project's integral enumerator."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import subprocess
import sys
from time import perf_counter

from flint import fmpz_mat
from public_forms import lower_form, verify_small_search_range


def numbers(line):
    return list(map(int, re.findall(rb'-?\d+', line)))


def matrix_bytes(rows):
    return ('[' + '\n'.join('[' + ' '.join(map(str, row)) + ']' for row in rows) + ']\n').encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode_words(words):
    return json.dumps(words, separators=(',', ':')).encode()


def rotations(word):
    v = tuple(word)
    result = set()
    for _ in range(2 * len(v)):
        result.add(v)
        v = (-v[-1], *v[:-1])
    return result


def read_instance(args):
    if args.d8:
        n = 8
        # D8 is the kernel of coefficient sum modulo 2. Both solvers receive
        # the same common scale to make the triangular lower weights positive.
        rows = [[0] * n for _ in range(n)]
        rows[0][0] = 2
        for i in range(1, n):
            rows[i][0], rows[i][i] = -1, 1
        return rows, True, 8, digest(matrix_bytes(rows))
    raw = args.instance.read_bytes()
    lines = raw.splitlines()
    n, _, _ = numbers(lines[-2])
    poly = numbers(lines[-1])
    rows = [numbers(line) for line in lines[:n]]
    assert len(lines) == n + 3 and len(rows) == n and all(len(r) == n for r in rows)
    assert rows[0][0] > 1
    assert all(r[1:] == [int(i == j) for j in range(1, n)] for i, r in enumerate(rows))
    return rows, poly == [1] + [0] * (n - 1) + [1], 1, digest(raw)


def belongs(w, hnf):
    return len(w) == len(hnf) and (w[0] - sum(w[j] * hnf[j][0] for j in range(1, len(w)))) % hnf[0][0] == 0


def checked_word(raw, hnf, scale, cap):
    assert len(raw) == len(hnf) and all(type(z) is int and z % scale == 0 for z in raw)
    w = tuple(z // scale for z in raw)
    assert belongs(w, hnf) and 0 < sum(z*z for z in w) <= cap
    return w


def prepare_basis(args, original):
    if args.basis:
        data = args.basis.read_bytes()
        command = None
    else:
        command = ['fplll', '-a', 'bkz', '-b', str(min(len(original), 20)), '-bkzmaxloops', '2', '-of', 'b']
        proc = subprocess.run(command, input=matrix_bytes(original), capture_output=True)
        if proc.returncode not in (0, 8):  # 8 is the requested BKZ tour limit
            raise RuntimeError(proc.stderr.decode())
        data = proc.stdout
    rows = [numbers(s) for s in data.splitlines() if numbers(s)]
    assert len(rows) == len(original) and all(belongs(r, original) for r in rows)
    assert abs(fmpz_mat(rows).det()) == original[0][0]
    return rows, command


def count(args, engine):
    original, cyclic, scale, input_hash = read_instance(args)
    n = len(original)
    started = perf_counter()
    rows, prepare_command = prepare_basis(args, original)
    if engine == 'fplll-svp':
        # The CLI sees the unscaled verified basis only. Its answer is certified
        # by proved SVP, independently of the radius used by either ball task.
        payload = matrix_bytes(rows)
        info = dict(input_sha256=input_hash, basis_sha256=digest(payload), rank=n,
                    common_scale=1, cap=None, prepare_command=prepare_command,
                    checked_basis_seconds=perf_counter() - started, task='one_proved_shortest_vector')
        print(json.dumps(dict(event='basis_ready', **info)), file=sys.stderr, flush=True)
        command = ['fplll', '-a', 'svp', '-m', 'proved', '-of', 's']
        started = perf_counter()
        proc = subprocess.run(command, input=payload, capture_output=True, check=True)
        elapsed = perf_counter() - started
        word = tuple(numbers(proc.stdout))
        assert any(word) and belongs(word, original)
        squared_norm = sum(x*x for x in word)
        generated = rotations(word) if cyclic else {word, tuple(-x for x in word)}
        assert all(belongs(v, original) and sum(x*x for x in v) == squared_norm for v in generated)
        return dict(**info, command=command, enumerator_input_sha256=digest(payload),
                    enumerator_seconds=elapsed, squared_minimum=squared_norm, optimality='fplll proved SVP',
                    explicit_words_returned=1, returned_word=word, returned_word_sha256=digest(encode_words(word)),
                    symmetry='signed cyclic rotations' if cyclic else 'global sign',
                    distinct_symmetry_candidates=len(generated), symmetry_words_sha256=digest(encode_words(sorted(generated))),
                    shell_completeness='untested by this task')
    cap = args.cap if args.cap is not None else min(sum(z*z for z in r) for r in rows)
    if cap <= 0:
        raise ValueError('Use a positive squared cap')
    b = fmpz_mat(rows) * scale
    basis_info = dict(input_sha256=input_hash, basis_sha256=digest(matrix_bytes(rows)), rank=n,
                      common_scale=scale, cap=cap, prepare_command=prepare_command,
                      checked_basis_seconds=perf_counter() - started)
    print(json.dumps(dict(event='basis_ready', **basis_info)), file=sys.stderr, flush=True)
    if engine == 'fplll':
        command = [str(args.fplll_ball.resolve()), str(cap * scale**2)]
        payload = matrix_bytes(b.tolist())
        started = perf_counter()
        # Forward completed pair events to the supervisor even if this worker is killed.
        env = {**os.environ, 'FPLLL_BACKEND': args.backend, 'FPLLL_PROGRESS': '1' if args.progress else '0'}
        proc = subprocess.run(command, input=payload, stdout=subprocess.PIPE, env=env, check=True)
        elapsed = perf_counter() - started
        result = json.loads(proc.stdout)
        raw_words = result.pop('vectors')
        assert len(raw_words) == result['signed_count'] == 2 * result['half_count']
        assert result.get('backend_setting') == args.backend
    else:
        setup = perf_counter()
        s, weights, triangle = lower_form(b * b.transpose())
        verify_small_search_range(cap * scale**2, s, weights, triangle)
        lines = [[n, s, cap * scale**2, 10_000_000_000], weights, *[row[i:] for i, row in enumerate(triangle)]]
        payload = '\n'.join(' '.join(map(str, row)) for row in lines).encode()
        lower_setup = perf_counter() - setup
        command = [str(args.project_ball.resolve())]
        started = perf_counter()
        proc = subprocess.run(command, input=payload, capture_output=True, check=True)
        elapsed = perf_counter() - started
        nodes, leaves = numbers(proc.stderr)
        coeff = [numbers(line) for line in proc.stdout.splitlines()]
        assert len(coeff) == leaves
        raw_words = []
        for z in coeff:
            if any(z):
                word = list(map(int, (fmpz_mat([z]) * b).tolist()[0]))
                if sum(x*x for x in word) <= cap * scale**2:
                    raw_words.extend((word, [-x for x in word]))
        result = dict(nodes=nodes, lower_form_leaves_including_zero=leaves, lower_form_setup_seconds=lower_setup)
    words = sorted(checked_word(w, original, scale, cap) for w in raw_words)
    population = set(words)
    assert len(population) == len(words) and all(tuple(-x for x in w) in population for w in words)
    grades = [sum(z*z for z in w) for w in words]
    best = min(grades, default=None)
    shell = [w for w, q in zip(words, grades) if q == best]
    orbit_count = None
    if cyclic:
        outside = set(shell)
        orbit_count = 0
        while outside:
            orbit = rotations(next(iter(outside)))
            assert orbit <= outside
            outside -= orbit
            orbit_count += 1
    if args.vectors:
        args.vectors.write_bytes(encode_words(words) + b'\n')
    result.update(basis_info, task='complete_closed_ball', command=command, enumerator_input_sha256=digest(payload), enumerator_seconds=elapsed,
                  population=len(words), grade_counts=dict(Counter(grades)), squared_minimum=best,
                  signed_shortest=len(shell), antipodal_pairs=len(shell)//2, rotation_orbits=orbit_count,
                  ball_sha256=digest(encode_words(words)), shell_sha256=digest(encode_words(shell)))
    return result


def progress_record(args, engine, stderr):
    """A completed, checked event supplies one pair. A cut-off final line supplies none."""
    original, _, scale, input_hash = read_instance(args)
    basis = None
    pairs = []
    seen = set()
    for line in stderr.splitlines(keepends=True):
        if not line.endswith(b'\n') or not line.startswith(b'{'):
            continue
        event = json.loads(line)
        if event.get('event') == 'basis_ready':
            assert basis is None and event['input_sha256'] == input_hash
            if engine == 'fplll-svp':
                assert event['common_scale'] == 1 and event['cap'] is None
            else:
                assert event['common_scale'] == scale and (args.cap is None or event['cap'] == args.cap)
            basis = {k:v for k, v in event.items() if k != 'event'}
        elif event.get('event') == 'pair':
            assert engine == 'fplll' and args.progress and basis is not None
            w = checked_word(event['vector'], original, scale, basis['cap'])
            opposite = tuple(-z for z in w)
            assert w not in seen and opposite not in seen
            seen.update((w, opposite))
            assert event['squared_norm'] == sum(z*z for z in w) * scale**2
            assert event['half_count'] == len(seen)//2 and event['signed_count'] == len(seen)
            assert event['elapsed_ms'] >= (pairs[-1]['elapsed_ms'] if pairs else 0)
            pairs.append(dict(elapsed_ms=event['elapsed_ms'], vector=w))
    if not args.progress or engine != 'fplll':
        return basis or {}
    return dict(**(basis or {}), verified_pairs_observed=len(pairs), verified_signed_words_observed=len(seen),
                observed_words_sha256=digest(encode_words(sorted(seen))), observed_pairs=pairs)


def provenance(path):
    return dict(path=str(path), sha256=digest(path.read_bytes()))


def trial(args, engine, rep):
    started = perf_counter()
    command = [sys.executable, __file__, *sys.argv[1:], '--worker', engine]
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True)
    try:
        stdout, stderr = proc.communicate(timeout=args.seconds)
        wall_seconds = perf_counter() - started
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        _, stderr = proc.communicate()
        wall_seconds = perf_counter() - started
        return dict(status='timeout', engine=engine, repeat=rep, wall_seconds=wall_seconds,
                    **progress_record(args, engine, stderr))
    if proc.returncode:
        return dict(status='failed', engine=engine, repeat=rep, wall_seconds=wall_seconds,
                    returncode=proc.returncode, diagnostic=stderr.decode(errors='replace')[-4000:])
    completed = json.loads(stdout)
    observed = progress_record(args, engine, stderr)
    if 'verified_signed_words_observed' in observed:
        assert observed['verified_signed_words_observed'] == completed['population']
        assert observed['observed_words_sha256'] == completed['ball_sha256']
    return dict(status='complete', engine=engine, repeat=rep, wall_seconds=wall_seconds, **completed, **{
        k: v for k, v in observed.items() if k not in completed})


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--instance', type=Path, help='Official seed-zero coefficient HNF file')
    g.add_argument('--d8', action='store_true', help='Use the rank-eight checkerboard lattice as a tie control')
    p.add_argument('--basis', type=Path, help='Prepared basis to verify against the HNF; otherwise use BKZ-20')
    p.add_argument('--cap', type=int, help='Inclusive squared cap in original coordinates; otherwise use the best basis row')
    p.add_argument('--fplll-ball', type=Path, required=True, help='Compiled libfplll closed-ball adapter')
    p.add_argument('--project-ball', type=Path, help='Compiled integral lower-form enumerator, to compare both methods')
    p.add_argument('--backend', choices=('default', 'native'), default='default', help='Select the installed fplll default or force its internal traversal')
    p.add_argument('--one-vector', action='store_true', help='Also run fplll proved SVP on the same unscaled basis, without a supplied radius')
    p.add_argument('--progress', action='store_true', help='Capture, time and verify each fplll sign pair, including on timeout')
    p.add_argument('--repeat', type=int, default=1, help='Fresh worker processes per method, alternating order')
    p.add_argument('--seconds', type=int, default=600, help='Wall limit per complete worker, including setup and verification')
    p.add_argument('--output', type=Path, required=True, help='JSON trial results with source, executable and input hashes')
    p.add_argument('--vectors', type=Path, help='Write the final completed sorted signed ball as JSON')
    p.add_argument('--worker', choices=('project','fplll','fplll-svp'), help=argparse.SUPPRESS)
    args = p.parse_args()
    if not __debug__:
        raise ValueError('Run without Python -O; this benchmark verifies exact memberships using assertions')
    if args.repeat < 1 or args.seconds < 1 or (args.cap is not None and args.cap <= 0):
        p.error('repeat, seconds and any explicit cap must be positive')
    if args.worker:
        print(json.dumps(count(args, args.worker)))
        return
    here = Path(__file__).resolve().parent
    original, _, _, input_hash = read_instance(args)
    sources = ['count_panel.py','public_forms.py','fplll_ball.cpp']
    if args.project_ball:
        sources.append('closed_ball.cpp')
    fplll_exe = Path(shutil.which('fplll')).resolve()
    binaries = dict(fplll_cli=provenance(fplll_exe), fplll_ball=provenance(args.fplll_ball.resolve()))
    if args.project_ball:
        binaries['project_ball'] = provenance(args.project_ball.resolve())
    table = dict(platform=platform.platform(), python=sys.version, argv=sys.argv[1:],
                 fplll=subprocess.check_output([str(fplll_exe),'--version'], text=True).splitlines()[0],
                 sources={name:digest((here/name).read_bytes()) for name in sources}, binaries=binaries,
                 input_sha256=input_hash, rank=len(original), requested_cap=args.cap, requested_backend=args.backend,
                 requested_basis=provenance(args.basis.resolve()) if args.basis else None, progress=args.progress, one_vector=args.one_vector,
                 limit_seconds=args.seconds, time_unit='seconds', timeout_counts='verified observed words only', trials=[])
    engines = ['fplll', 'project'] if args.project_ball else ['fplll']
    if args.one_vector:
        engines.append('fplll-svp')
    for rep in range(1, args.repeat+1):
        offset = (rep - 1) % len(engines)
        for engine in engines[offset:] + engines[:offset]:
            result = trial(args, engine, rep)
            table['trials'].append(result)
            args.output.write_text(json.dumps(table, indent=2) + '\n')
            if result['status'] == 'failed':
                sys.exit(f"{engine} failed: {result['diagnostic']}")
    digests = {}
    for t in table['trials']:
        if t['status'] == 'complete' and t['task'] == 'complete_closed_ball':
            assert digests.setdefault(t['cap'], t['ball_sha256']) == t['ball_sha256']


if __name__ == '__main__':
    main()
