"""Replay the complete rank-64 shell against the official extracted HNF."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent


def rotate(word):
    return (-word[-1], *word[:-1])


def positive_definite(matrix):
    # All roots of det(tI + matrix) are real. Its positive coefficients
    # exclude zero and positive roots.
    return matrix == matrix.transpose() and all(c > 0 for c in (-matrix).charpoly().coeffs())


def replay(instance, executable, cert=None):
    n = 64
    if cert is None:
        cert = json.loads((HERE / "rank64.json").read_text())
    data = instance.read_bytes()
    assert hashlib.sha256(data).hexdigest() == cert["input_sha256"]
    rows = [list(map(int, re.findall(rb"-?\d+", line))) for line in data.splitlines()[:n]]
    index, root = rows[0][0], -rows[1][0] % rows[0][0]
    powers = [pow(root, i, index) for i in range(n)]
    assert pow(root, n, index) == index - 1
    assert all(row[1:] == [int(i == j) for j in range(1, n)] for i, row in enumerate(rows))

    def belongs(word):
        return len(word) == n and sum(x * y for x, y in zip(word, powers)) % index == 0

    basis = fmpz_mat(cert["basis"])
    assert all(belongs(row) for row in rows + cert["basis"]) and abs(basis.det()) == index
    public = tuple(cert["public_word"])
    cap = sum(x*x for x in public)
    assert belongs(public) and cap == 4_906_283
    gram = basis * basis.transpose()
    scale = cert["scale"]
    triangular = fmpz_mat(cert["triangular"])
    assert all(triangular[i, j] == (scale if i == j else 0)
               for i in range(n) for j in range(i+1))

    def form(weights):
        diagonal = fmpz_mat(n, n)
        for i, weight in enumerate(weights):
            diagonal[i, i] = weight
        return triangular.transpose() * diagonal * triangular

    lower, orbit = cert["lower_weights"], cert["orbit_weights"]
    assert len(lower) == len(orbit) == n and min(lower) > 0 and min(orbit) >= 0
    assert positive_definite(scale**2 * gram - form(lower))
    orbit_sum = fmpz_mat(n, n)
    shifted = cert["basis"]
    inverse_basis = basis.inv()
    orbit_form = form(orbit)
    for _ in range(n):
        action = fmpz_mat(shifted) * inverse_basis
        assert all(x.denominator == 1 for x in action.entries())
        action = fmpz_mat([[int(x) for x in row] for row in action.tolist()])
        orbit_sum += action * orbit_form * action.transpose()
        shifted = [rotate(row) for row in shifted]
    assert fmpz_mat(shifted) == -basis and positive_definite(n * scale**2 * gram - orbit_sum)

    inverse_gram = gram.inv()
    bounds = [math.isqrt(int(cap * inverse_gram[i,i])) for i in range(n)]
    tree = [[scale, cap, 5_000_000_000], lower, orbit, bounds, *cert["triangular"]]
    payload = "\n".join(" ".join(map(str, row)) for row in tree)
    run = subprocess.run([str(executable.resolve())], input=payload, text=True,
                         capture_output=True, check=True)
    nodes, leaves = map(int, run.stderr.split())
    candidates = [list(map(int, row.split())) for row in run.stdout.splitlines()]
    assert len(candidates) == leaves and all(len(row) == n for row in candidates)
    shell = set()
    for candidate in candidates:
        word = tuple(map(int, (fmpz_mat([candidate]) * basis).tolist()[0]))
        grade = sum(x*x for x in word)
        if 0 < grade <= cap:
            assert grade == cap
            for _ in range(2*n):
                assert belongs(word)
                shell.add(word)
                word = rotate(word)
    digest = hashlib.sha256(json.dumps(sorted(shell), separators=(",", ":")).encode()).hexdigest()
    assert public in shell and len(shell) == 128 and digest == cert["shell_sha256"]
    return dict(squared_minimum=cap, shell_size=len(shell), shell_sha256=digest,
                nodes=nodes, leaves=leaves)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    print(json.dumps(replay(args.instance, args.executable), indent=2))
