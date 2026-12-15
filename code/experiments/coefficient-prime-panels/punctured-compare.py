"""Matched native comparisons on the two published three-root inputs."""
import argparse
import hashlib
from io import StringIO
import json
import os
from pathlib import Path
import platform
import re
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import flint
from flint import fmpz_mat, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
F = runpy.run_path(str(HERE / 'punctured-fibers.py'))
LIMIT = 15
ARMS = ['packets', 'full-lll', 'fplll-lll']
STRONG = ['full-bkz20', 'fplll-bkz20']


def matrix_bytes(rows):
    return ('[' + '\n'.join('['+' '.join(map(str, row))+']' for row in rows) + ']\n').encode()


def parent_basis(p, roots):
    # Remainders modulo the three linear checks generate their exact common kernel.
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    factor = ring.one()
    for root in roots:
        factor *= x - root
    rows = [[0]*64 for _ in range(64)]
    for i in range(64):
        if i < 3:
            rows[i][i] = p
        else:
            rows[i][i] = 1
            rem = (x**i) % factor
            for j in range(3):
                rows[i][j] = -int(rem[j])
    parent = fmpz_mat(rows)
    assert abs(parent.det()) == p**3
    return parent


def check_shell(words, cap, roots, p, expected):
    assert len(words) == 128 and len(set(map(tuple, words))) == len(words)
    for word in words:
        assert len(word) == 64 and sum(x*x for x in word) == cap
        assert all(sum(x*pow(r, j, p) for j, x in enumerate(word)) % p == 0 for r in roots)
    digest = hashlib.sha256(json.dumps(sorted(words), separators=(',', ':')).encode()).hexdigest()
    assert digest == expected
    return digest


def run_worker(case, arm, binary, ranges_only=False):
    p, expected_cap, expected = F['CASES'][case]
    cap = None if arm == 'packets-capfree' else expected_cap
    started = perf_counter()
    roots, beta = F['fiber'](p)
    parent = parent_basis(p, roots[:3])
    hnf = parent.hnf()
    result = dict(prime=p, arm=arm, input_hnf_sha256=hashlib.sha256(matrix_bytes(hnf.tolist())).hexdigest(),
                  common_input_seconds=perf_counter()-started, stages={})

    def run_native(label, cmd, input_data, limited_codes=(0,)):
        result['active_stage'] = label
        start = perf_counter()
        try:
            got = subprocess.run(cmd, input=input_data, capture_output=True, timeout=LIMIT)
            if got.returncode not in limited_codes:
                raise ValueError(got.stderr.decode())
            return got.stdout
        finally:
            result['stages'][label] = perf_counter() - start

    def preflight(label, data, origin_only=False):
        start = perf_counter()
        receipt = F['range_check'](data, origin_only)
        receipt['preflight_seconds'] = perf_counter()-start
        result.setdefault('range_checks', {})[label] = receipt

    def origin(basis, cap):
        start = perf_counter()
        data = StringIO()
        print(p, beta, 0, cap, file=data)
        F['write_search_data'](data, basis, p, cap, origin_only=True)
        result['origin_search_data_seconds'] = perf_counter() - start
        payload = data.getvalue()
        preflight('origin', payload, True)
        if ranges_only:
            return []
        got = json.loads(run_native('closed_ball', [binary, '--origin'], payload.encode()))
        result['origin_nodes'] = got['nodes']
        result['origin_leaves'] = got['leaves']
        return got['words']

    try:
        if arm in ('packets', 'packets-capfree'):
            powers = [pow(beta, i, p) for i in range(16)]
            child = F['basis_for_check'](powers, p)
            if cap is None:
                got = run_native('child_proved_svp', ['fplll','-a','svp','-m','proved'],
                                 matrix_bytes(child.tolist()))
                vector = list(map(int, re.findall(rb'-?\d+', got)))
                assert len(vector) == 16 and any(vector)
                assert sum(x*y for x, y in zip(vector, powers)) % p == 0
                cap = sum(x*x for x in vector)
                result['acquired_child_word'] = vector
                result['acquired_cap'] = cap
            short = origin(child, cap)
            if cap >= 7:
                now = perf_counter()
                pair_data = F['pair_input'](p, roots, beta, powers, child, cap)
                result['pair_search_data_seconds'] = perf_counter() - now
                preflight('mixed', pair_data)
                if not ranges_only:
                    mixed = json.loads(run_native('mixed_search', [binary], pair_data.encode()))
                    assert not mixed['mixed_through_cap']
                    result['pair_tree'] = mixed
            words = []
            for packet in short:
                for i in range(4):
                    w = [0]*64
                    w[i::4] = packet
                    words.append(w)
        else:
            now = perf_counter()
            basis = parent.lll()
            assert basis.hnf() == hnf
            result['initial_lll_seconds'] = perf_counter()-now
            if arm.endswith('bkz20'):
                got = run_native('bkz20', ['fplll','-a','bkz','-b','20','-bkzmaxloops','4'],
                                 matrix_bytes(basis.tolist()), (0, 8))
                rows = [list(map(int,re.findall(rb'-?\d+', row))) for row in got.splitlines()
                        if re.search(rb'\d', row)]
                basis = fmpz_mat(rows)
                assert basis.nrows() == basis.ncols() == 64 and basis.hnf() == hnf
            if arm.startswith('fplll'):
                got = run_native('proved_svp', ['fplll','-a','svp','-m','proved'], matrix_bytes(basis.tolist()))
                w = list(map(int,re.findall(rb'-?\d+', got)))
                assert len(w) == 64 and sum(x*x for x in w) == cap
                assert all(sum(x*pow(r, j, p) for j, x in enumerate(w)) % p == 0 for r in roots[:3])
                result['word'] = w
                words = None
            else:
                words = origin(basis, cap)
        result.pop('active_stage', None)
        if ranges_only:
            result['status'] = 'search ranges verified'
            return result
        if words is None:
            result['status'] = 'one shortest word'
        else:
            result['shell_sha256'] = check_shell(words, cap, roots[:3], p, expected)
            result['status'] = 'complete shell'
            result['shell_size'] = len(words)
        assert cap == expected_cap
        result['squared_minimum'] = cap
    except subprocess.TimeoutExpired:
        result['status'] = 'timeout'
    result['worker_seconds'] = perf_counter()-started
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--range-audit', action='store_true',
                        help='regenerate and bound all distinct native search inputs without running enumeration')
    parser.add_argument('--append-capfree', action='store_true',
                        help='append only the cap-free series to existing matched raw trials')
    parser.add_argument('--worker', nargs=3, metavar=('CASE','ARM','BINARY'), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not __debug__:
        raise ValueError('Enable Python assertions')
    if args.range_audit:
        receipts = []
        for case in range(2):
            for arm in (['packets', 'full-lll'] + (['full-bkz20'] if case else [])):
                receipts.append(run_worker(case, arm, None, ranges_only=True))
        assert all(r['status'] == 'search ranges verified' for r in receipts)
        encoded = json.dumps(receipts, indent=2)+'\n'
        if args.output:
            args.output.write_text(encoded)
        else:
            print(encoded, end='')
        return
    if args.worker:
        case, arm, binary = args.worker
        print(json.dumps(run_worker(int(case), arm, binary)))
        return
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
    report = dict(platform=platform.platform(), python=platform.python_version(),
                  flint=flint.__version__, solver_limit_seconds=LIMIT,
                  compiler=subprocess.check_output(['c++','--version'],text=True).splitlines()[0],
                  fplll=subprocess.check_output(['fplll','--version'], text=True,
                                                stderr=subprocess.STDOUT).strip().splitlines()[0],
                  schedule='Three rotated serial rounds, two extra BKZ20 hard-input arms on round one. Drop each case/arm after its first timeout.',
                  timing='Fresh Python process from launch through exit, including imports, common HNF construction, preprocessing, solver and original-coordinate verification. Compilation billed once.',
                  runs=[])
    if sys.platform == 'darwin':
        report['cpu'] = subprocess.check_output(['sysctl','-n','machdep.cpu.brand_string'],text=True).strip()
    if args.append_capfree:
        if not args.output:
            parser.error('--append-capfree requires an existing --output')
        prior = json.loads(args.output.read_text())
        assert prior['platform'] == report['platform'] and prior['compiler'] == report['compiler']
        assert not any(r['arm'] == 'packets-capfree' for r in prior['runs'])
        report = prior
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'enumerate'
        start = perf_counter()
        subprocess.run(['c++','-std=c++17','-O3',str(HERE/'punctured-pairs.cpp'),'-o',binary],check=True)
        compile_key = 'capfree_compilation_seconds' if args.append_capfree else 'compilation_seconds'
        report[compile_key] = perf_counter()-start
        report['capfree_schedule'] = 'Separate series. Three alternating case rounds. The child SVP call provides the search cap in each fresh process.'
        blocked = set()
        schedule = []
        if not args.append_capfree:
            for repeat in range(3):
                ordered = ARMS[repeat:] + ARMS[:repeat]
                for case in range(2):
                    arms = ordered + (STRONG if case == 1 and repeat == 0 else [])
                    schedule.extend((repeat,case,arm) for arm in arms)
        for repeat in range(3):
            schedule.extend((repeat,case,'packets-capfree') for case in range(2))
        for repeat, case, arm in schedule:
            if (case, arm) in blocked:
                continue
            start = perf_counter()
            output = subprocess.check_output([sys.executable, __file__, '--worker',
                                              str(case), arm, binary], env=env)
            elapsed = perf_counter()-start
            result = json.loads(output)
            result.update(round=repeat+1, process_wall_seconds=elapsed)
            report['runs'].append(result)
            print(case, arm, result['status'], round(elapsed,3), flush=True, file=sys.stderr)
            if args.output:
                args.output.write_text(json.dumps(report, indent=2)+'\n')
            if result['status'] == 'timeout':
                blocked.add((case, arm))
    assert len({r['input_hnf_sha256'] for r in report['runs']}) == 2
    if not args.output:
        print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
