"""Compare structured and general phase readouts on a checked frame."""
import argparse
import gzip
import json
from pathlib import Path
from time import process_time

from flint import fmpz_mat

from run import digest, phase, phase_general, squared
from verification import Basis, parse_vector


def read(path):
    data = path.read_bytes()
    return gzip.decompress(data) if data.startswith(b'\x1f\x8b') else data


def compare(fixture, frame):
    hnf = read(fixture)
    basis = read(frame)
    original = Basis.read(hnf)
    polynomial = parse_vector(hnf.strip().splitlines()[-1].decode('ascii'))
    rows = [list(map(int, line.split())) for line in basis.splitlines()]
    d = len(rows)
    if not 1 <= d <= original.rank or any(len(row) != d for row in rows):
        raise ValueError('Invalid square coefficient section')
    if abs(fmpz_mat(rows).det()) != original.column[0]:
        raise ValueError('Wrong coefficient-section determinant')
    physical = [row + [0]*(original.rank - d) for row in rows]
    for row in physical:
        original.verify(row)
    start = process_time()
    general = [phase_general(row, polynomial, original.index) for row in physical]
    general_cpu = process_time() - start
    start = process_time()
    fast = [phase(row, polynomial, original.index) for row in physical]
    fast_cpu = process_time() - start
    for (before, _), (after, _) in zip(general, fast):
        q_old, _ = original.verify(before)
        q_new, _ = original.verify(after)
        if q_new > q_old:
            raise ArithmeticError('Structured readout lost a word')
    return dict(rank=original.rank, index=original.index, seed=original.seed,
                fixture_sha256=digest(hnf), basis_sha256=digest(basis),
                basis_file=frame.name, rows=d, paired_words_and_recipes=sum(a == b for a, b in zip(general, fast)),
                general_cpu=general_cpu, structured_cpu=fast_cpu,
                general_best_q=min(squared(word) for word, _ in general),
                structured_best_q=min(squared(word) for word, _ in fast),
                signatures_sha256=digest(json.dumps(fast, separators=(',', ':')).encode()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('frame', type=Path)
    parser.add_argument('--output', type=Path)
    a = parser.parse_args()
    rendered = json.dumps(compare(a.fixture, a.frame), indent=2) + '\n'
    if a.output:
        a.output.write_text(rendered)
    else:
        print(rendered, end='')
