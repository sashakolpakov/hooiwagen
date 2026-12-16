"""Replay two affine 48-dimensional enumerations on each published rank-512 frame."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile

from flint import fmpz_mat as Z


HERE = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def wire(rows):
    return '\n'.join(' '.join(map(str, row)) for row in rows).encode() + b'\n'


def check(seed, prefix, data, clock_rows, binary):
    fixture_bytes = (prefix / 'fixtures.json').read_bytes()
    assert digest(fixture_bytes) == data['fixture']
    fixture = json.loads(fixture_bytes)[seed]
    modulus, root = (int(fixture[k], 16) for k in ('modulus', 'root'))
    assert fixture['seed'] == seed == data['seed'] and fixture['hnf_sha'] == data['hnf']
    compressed = (prefix / f'frame-{seed}.gz').read_bytes()
    assert digest(compressed) == data['frame']
    rows = struct.unpack_from('<81920i', gzip.decompress(compressed))
    basis = Z(160, 512, rows)
    evaluation = Z([[pow(root, j, modulus)] for j in range(512)])
    assert all(x % modulus == 0 for x in (basis * evaluation).entries())
    head = Z(basis.tolist()[:48])
    tail = Z(basis.tolist()[48:])
    for order, chart in data['orders'].items():
        u = Z(chart['transform'])
        assert abs(u.det()) == 1
        h = u * head
        gram = h * h.transpose()
        iv, den = gram.inv().numer_denom()
        assert den > 0
        lower = chart['lower']
        assert [len(row) for row in lower] == list(range(1, 49))
        t = Z([row + [0] * (48 - len(row)) for row in lower])
        residual = gram * 128**2 - t * t.transpose()
        # Fraction-free elimination returns the leading minors on its diagonal
        # when there are no row exchanges.
        ff, _, perm, rank = residual._fflu()
        assert rank == 48 and perm == list(range(48)) and all(ff[i, i] > 0 for i in range(48))
        for panel, batch in data['banks'].items():
            labels = batch['labels']
            assert len(labels) == 64 and all(len(row) == 112 for row in labels)
            assert digest(b''.join(struct.pack('<112i', *row) for row in labels)) == batch['bytes_sha']
            words = Z(labels) * tail
            cross = words * h.transpose()
            centers = cross * iv
            integral, fractional, budgets = [], [], []
            cap = batch['cap']
            if panel == 'first64':
                assert cap == fixture['incumbent']
            for w, c, n in zip(words.tolist(), cross.tolist(), centers.tolist()):
                p = den * sum(x*x for x in w) - sum(x*y for x, y in zip(c, n))
                assert p >= 0
                m = [(2*x + den) // (2*den) for x in n]
                integral.append(m)
                fractional.append([x - den*y for x, y in zip(n, m)])
                budgets.append((cap*den - p)*128**2 // den)
            offsets = Z(fractional) * t
            packet = [[64], [x for row in lower for x in row], [0]*48]
            for budget, row in zip(budgets, offsets.tolist()):
                packet.append([budget, *[(2*x + den) // (2*den) for x in row], *([0]*48)])
            raw = wire(packet)
            expected = batch['runs'][order]
            assert digest(raw) == expected['packet']
            result = subprocess.run([binary], input=raw, capture_output=True, check=True)
            statuses, hits = [], []
            for line in result.stdout.splitlines():
                op, index, *body = line.split()
                i = int(index)
                assert i == len(statuses)
                if op == b'R':
                    statuses.append(list(map(int, body)))
                    continue
                assert op == b'L' and len(body) == 48
                z = [int(value) - m for value, m in zip(body, integral[i])]
                physical = Z([z]) * h + Z([labels[i]]) * tail
                q = int(sum(x*x for x in physical.entries()))
                if q <= cap:
                    word = [int(x) for x in physical.entries()]
                    assert q > 0 and (physical * evaluation)[0, 0] % modulus == 0
                    hits.append([i, q, digest(json.dumps(word, separators=(',', ':')).encode())])
            assert statuses == expected['statuses'] and hits == expected['hits']
            clock = next(r for r in clock_rows if (r['seed'],r['bank'],r['mode']) == (seed,panel,order))
            nodes = sum(r[0] for r in statuses)
            guarded = sum(r[2] for r in statuses)
            assert (nodes, guarded, 64-guarded) == (clock['nodes'],clock['guarded'],clock['completed'])
            assert [r[:2] for r in hits] == clock['accepted']
            print(seed, panel, order, nodes, 'nodes,', guarded, 'guarded,', len(hits), 'hits', flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--prefix-codes', type=Path, default=HERE.parent/'prefix-codes')
    args = parser.parse_args()
    examples = json.loads(gzip.decompress((HERE/'examples.json.gz').read_bytes()))
    clocks = json.loads((HERE/'timed.json').read_bytes())['rows']
    assert len(examples) == 2 and len(clocks) == 8
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / 'tree'
        subprocess.run(['c++', '-O3', '-std=c++17', str(HERE/'tree.cpp'), '-o', str(binary)], check=True)
        for s, data in enumerate(examples):
            check(s, args.prefix_codes, data, clocks, binary)


if __name__ == '__main__':
    main()
