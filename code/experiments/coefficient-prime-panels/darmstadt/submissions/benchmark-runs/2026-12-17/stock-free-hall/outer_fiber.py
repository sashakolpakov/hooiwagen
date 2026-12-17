"""Run one exact last-coordinate fiber and keep verified partial returns."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

from flint import fmpz_mat

from refine import read
from run import Basis, HERE, cpu, digest

sys.path.insert(0, str(HERE.parents[3]))
from public_forms import lower_form, verify_small_search_range


def execute(options):
    original = Basis.read(read(options.fixture))
    n = original.rank
    frame = read(options.basis)
    metadata = options.parent.read_bytes()
    parent = json.loads(metadata)
    if parent['hnf_sha'] != original.sha or parent['basis_sha'] != digest(frame):
        raise ValueError('Input or basis hash differs from the preparation receipt')
    rows = [list(map(int, line.split())) for line in frame.splitlines()]
    if len(rows) != n or any(len(row) != n for row in rows):
        raise ValueError('The worker needs a full original basis')
    lattice = fmpz_mat(rows)
    if abs(lattice.det()) != original.column[0]:
        raise ValueError('Wrong original determinant')
    for row in rows:
        original.verify(row)
    scale, weights, triangle = lower_form(lattice * lattice.transpose())
    verify_small_search_range(options.cap, scale, weights, triangle)
    descriptor = [[n, scale, options.cap, options.nodes, options.suffix],
                  weights, *[row[i:] for i, row in enumerate(triangle)]]
    payload = '\n'.join(' '.join(map(str, row)) for row in descriptor).encode()
    start, wall = cpu(), time.monotonic()
    try:
        worker = subprocess.run([str(options.worker.resolve())], input=payload,
                                capture_output=True, check=False, timeout=options.seconds)
        stdout = worker.stdout
        nodes, leaves, reason = worker.stderr.decode().strip().split(maxsplit=2)
        nodes, leaves = int(nodes), int(leaves)
        complete = worker.returncode == 0 and reason == 'complete'
    except subprocess.TimeoutExpired as error:
        stdout = error.stdout or b''
        if not stdout.endswith(b'\n'):
            stdout = stdout.rpartition(b'\n')[0]
        nodes, leaves, reason, complete = None, None, 'wall time exceeded', False
    worker_cpu, worker_wall = cpu() - start, time.monotonic() - wall
    attempts = []
    for line in stdout.splitlines():
        coefficients = list(map(int, line.split()))
        if len(coefficients) != n or coefficients[-1] != options.suffix:
            raise ValueError('Unexpected coefficient leaf')
        if any(coefficients):
            word = list(map(int, (fmpz_mat([coefficients]) * lattice).tolist()[0]))
            q, t0 = original.verify(word)
            if q <= options.cap:
                attempts.append(dict(q=q, t0=t0, word=word, coefficient=coefficients))
    return dict(rank=n, index=original.index, seed=original.seed, hnf_sha=original.sha,
                basis_sha=digest(frame), prep_receipt_sha=digest(metadata), cap=options.cap,
                outer_suffix=options.suffix, node_guard=options.nodes, nodes=nodes,
                lower_leaves=leaves, termination=reason, complete_subtree=complete,
                CPU=cpu() - start, wall=time.monotonic() - wall, worker_cpu=worker_cpu,
                worker_wall=worker_wall, descriptor_sha256=digest(payload),
                native_source_sha256=digest((HERE/'diagnose_outer.cpp').read_bytes()),
                published_worker_sha256=digest((HERE.parents[3]/'closed_ball.cpp').read_bytes()),
                binary_sha256=digest(options.worker.read_bytes()), attempts=attempts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('parent', type=Path)
    parser.add_argument('basis', type=Path)
    parser.add_argument('--worker', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--cap', type=int, required=True)
    parser.add_argument('--nodes', type=int, required=True)
    parser.add_argument('--suffix', type=int, default=0)
    parser.add_argument('--seconds', type=float, default=75)
    args = parser.parse_args()
    args.output.write_text(json.dumps(execute(args), indent=2) + '\n')
