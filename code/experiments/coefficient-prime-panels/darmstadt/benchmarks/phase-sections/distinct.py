"""Optional test: distinct rational sections even up to signed original rotations."""
import gzip
import itertools
import json
from pathlib import Path
import sys
import time

folder = Path(__file__).resolve().parent
if not (folder / "certificates.json.gz").is_file():
    folder = folder / "phase-sections"
sys.path.insert(0, str(folder))
from verify import N, organizer


def echelon(rows, prime):
    rows = [row.copy() for row in rows]
    r = 0
    for j in range(len(rows[0])):
        i = next((k for k in range(r, len(rows)) if rows[k][j]), None)
        if i is None:
            continue
        rows[r], rows[i] = rows[i], rows[r]
        factor = pow(rows[r][j], -1, prime)
        rows[r] = [x*factor % prime for x in rows[r]]
        for k in range(len(rows)):
            if k != r:
                factor = rows[k][j]
                rows[k] = [(x-factor*y) % prime for x, y in zip(rows[k], rows[r])]
        r += 1
        if r == len(rows):
            break
    assert r == len(rows)
    return tuple(map(tuple, rows))


def verify(case, d, count):
    prime = 65537
    t = pow(3, (prime-1)//(2*d), prime)
    assert pow(t, d, prime) == prime-1
    stride = N//d
    powers = [pow(t, k, prime) for k in range(d)]
    donors = [[sum(x*y for x,y in zip(w[j::stride], powers)) % prime for j in range(stride)]
              for w in case["donors"][:count]]
    def rotate(row, exponent):
        for _ in range(exponent):
            row = [t*row[-1] % prime] + row[:-1]
        return row
    classes = set()
    for tail in itertools.product(range(stride), repeat=count-1):
        rows = [rotate(row, j) for row, j in zip(donors, (0,)+tail)]
        key = min(echelon([rotate(row,j) for row in rows], prime) for j in range(stride))
        assert key not in classes
        classes.add(key)
    return len(classes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    start = time.process_time()
    for record in json.loads(gzip.decompress((folder/"certificates.json.gz").read_bytes())):
        organizer(record)
        print(record["seed"], verify(record,128,2), verify(record,64,3))
    print("Total process CPU seconds", time.process_time() - start)
