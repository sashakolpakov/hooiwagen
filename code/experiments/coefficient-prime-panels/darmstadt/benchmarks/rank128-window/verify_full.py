"""Verify the exact full-HNF bounds using python-flint and the independent C++17 tree."""
import argparse
import gzip
import hashlib
import json
import math
import re
import subprocess
import time
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz_mat as IntegerMatrix

HERE = Path(__file__).resolve().parent
RANK = 128
GRID = 1 << 20
NODE_LIMIT = 3_500_000_000
CAPS = (2_200_000, 2_000_000)
HNF_HASHES = (
    '3eb868c277a23481ab377022b66f3773ac9e61b143230db5eabeabc5e25e62ff',
    'e1dd605346bb8350960605c15aeb706bf1f1b098ecced3e4e6d4f2f4437ad7c5',
)
BASIS_HASHES = (
    '47d092b3cc6fbce9601e4f569ec2a75908101437dd40748b601bff1f28ab6e80',
    '8fef9ef8a6d0e6fdea936d579359ba7670f089b16777657e5bf6f5dccdf33fc8',
)
FORM_HASHES = (
    '88d64ef6ccf4c701093ef9e0dfa860038b791a9e162537560c453b729f067404',
    '90f415b9322405a5a5370e327e5aae324843a2b4c4a14a142a3feb3f5253e490',
)


def read_challenge(seed, benchmarks):
    fixture = benchmarks / "attained-words-dec16/organizer-128.json"
    case = next(c for c in json.loads(fixture.read_bytes())["cases"] if c["seed"] == seed)
    modulus, root = int(case["P"], 16), int(case["root"], 16)
    rows = []
    for i in range(RANK):
        head = modulus if i == 0 else -pow(root, i, modulus) % modulus
        rows.append([head, *[int(i == j) for j in range(1, RANK)]])
    body = "[" + "".join("[" + " ".join(map(str, row)) + "]\n" for row in rows)
    body += f"]\n{RANK} {2 * RANK} {seed}\n"
    body += "[1" + " 0" * (RANK - 1) + " 1]\n"
    assert hashlib.sha256(body.encode()).hexdigest() == HNF_HASHES[seed] == case["original"]
    if seed == 0:
        saved = gzip.decompress((benchmarks / "rank128-window/hnf-128.gz").read_bytes())
        assert saved == body.encode()
    assert pow(root, RANK, modulus) == modulus - 1
    return modulus, root, IntegerMatrix(rows)


def strictly_positive(matrix):
    assert matrix == matrix.transpose()
    factors, _, pivot_order, rank = matrix._fflu()
    assert rank == RANK and pivot_order == list(range(RANK))
    assert all(factors[i, i] > 0 for i in range(RANK))


def weighted_gram(triangle, weights):
    diagonal = IntegerMatrix(RANK, RANK)
    for i, weight in enumerate(weights):
        diagonal[i, i] = weight
    return triangle.transpose() * diagonal * triangle


def prepare(seed, benchmarks, receipt):
    modulus, root, hnf = read_challenge(seed, benchmarks)
    basis_file = HERE / f"full-basis-{seed}.json.gz"
    compressed = basis_file.read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == BASIS_HASHES[seed]
    basis = IntegerMatrix(json.loads(gzip.decompress(compressed)))
    evaluations = IntegerMatrix(RANK, 1, [pow(root, j, modulus) for j in range(RANK)])
    assert abs(basis.det()) == modulus
    assert all(value % modulus == 0 for value in (basis * evaluations).entries())

    witness = receipt["upper_witness"]
    if seed:
        word = witness["word"]
        coefficients = witness["basis_coefficients"]
        assert len(coefficients) == 112 and all(type(x) is int for x in coefficients)
        assert (IntegerMatrix([coefficients + [0] * 16]) * basis).tolist() == [word]
    else:
        records = json.loads((benchmarks / "attained-words-dec16/words.json").read_bytes())
        word = next(v["coefficients"] for v in records if (v["rank"], v["seed"]) == (128, 0))
    assert len(word) == RANK and all(type(v) is int for v in word)
    assert sum(v * v for v in word) == witness["upper"] and witness["upper"] > 0
    first, remainder = divmod(word[0] - sum(word[i] * hnf[i, 0] for i in range(1, RANK)), modulus)
    assert remainder == 0 and (IntegerMatrix([[first, *word[1:]]]) * hnf).tolist() == [word]
    value = 0
    for v in reversed(word):
        value = (value * root + v) % modulus
    assert value == 0

    raw = gzip.decompress((HERE / f"full-forms-{seed}.txt.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == FORM_HASHES[seed]
    rows = [list(map(int, line.split())) for line in raw.splitlines()]
    scale, source_cap, source_extra, _ = rows[0]
    assert len(rows) == 4 + 2 * RANK and scale == 131072
    assert all(len(row) == RANK for row in rows[1:])
    assert min(rows[1]) > 0 and min(rows[2]) >= 0
    source_budget = source_cap * scale**2
    ticks = -(-source_extra * GRID // source_budget)
    assert source_budget * ticks // GRID == source_extra

    ordinary = IntegerMatrix(rows[4:4+RANK])
    reserve = IntegerMatrix(rows[4+RANK:])
    for matrix in (ordinary, reserve):
        assert all(matrix[i, i] == scale for i in range(RANK))
        assert all(matrix[i, j] == 0 for i in range(RANK) for j in range(i))
    ordinary_gram = weighted_gram(ordinary, rows[1])
    reserve_gram = weighted_gram(reserve, rows[2])
    physical_gram = basis * basis.transpose()
    strictly_positive(physical_gram * scale**2 - ordinary_gram)

    rotated_basis = IntegerMatrix([[-row[-1], *row[:-1]] for row in basis.tolist()])
    rational_shift = rotated_basis * basis.inv()
    assert all(x.denominator == 1 for x in rational_shift.entries())
    shift = IntegerMatrix(RANK, RANK, [int(x) for x in rational_shift.entries()])
    assert shift * basis == rotated_basis
    total = reserve_gram
    power = shift
    for _ in range(7):
        total += power * total * power.transpose()
        power = power * power
    assert power * basis == -basis
    strictly_positive(RANK * ticks * scale**2 * physical_gram - GRID * total)

    cap = CAPS[seed]
    budget = cap * scale**2
    inverse = ordinary_gram.inv()
    rows[0] = [scale, cap, ticks * budget // GRID, NODE_LIMIT]
    rows[3] = [math.isqrt(int((budget * inverse[i, i]).floor())) for i in range(RANK)]
    return ('\n'.join(' '.join(map(str, row)) for row in rows) + '\n').encode()


def main():
    if not __debug__:
        raise SystemExit('Use Python without -O so that proof assertions run.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seed', type=int, choices=(0, 1))
    parser.add_argument('--prepare-only', action='store_true')
    parser.add_argument('--benchmarks', type=Path, default=HERE.parent)
    options = parser.parse_args()
    started = time.process_time()
    receipt = json.loads((HERE / 'full-results.json').read_bytes())[options.seed]
    assert receipt['seed'] == options.seed and receipt['lower'] == CAPS[options.seed] + 1
    assert receipt['upper_witness']['upper'] == (8_757_825, 14_426_709)[options.seed]
    packet = prepare(options.seed, options.benchmarks, receipt)
    digest = hashlib.sha256(packet).hexdigest()
    assert digest == receipt['packet_sha']
    print(f'Checked HNF, full basis and exact inequalities in {time.process_time()-started:.2f} CPU s. Packet {digest}', flush=True)
    if options.prepare_only:
        return
    with TemporaryDirectory() as temporary:
        runner = Path(temporary) / "enumerate_full"
        subprocess.run(["c++", "-std=c++17", "-O3", str(HERE / "enumerate_full.cpp"), "-o", str(runner)], check=True)
        process = subprocess.run([runner], input=packet, capture_output=True, check=True)
    leaves = [list(map(int, line.split())) for line in process.stdout.splitlines()]
    assert len(leaves) == 1 and leaves[0][1:] == [0] * RANK
    completion = process.stderr.decode().splitlines()[-1].split()
    assert completion[0] == "complete"
    assert int(completion[1]) == receipt["visits"] and int(completion[2]) == 1
    print(f"Seed {options.seed} squared minimum in [{receipt['lower']}, {receipt['upper_witness']['upper']}], "
          f"{completion[1]} visits and {completion[3]} kernel CPU seconds.")




if __name__ == '__main__':
    main()
