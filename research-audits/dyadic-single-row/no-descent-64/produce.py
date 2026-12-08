"""Alexander Kolpakov. Frozen presentation producer; no LLL or SVP calls."""

from pathlib import Path
import datetime
import hashlib
import json
import platform
import subprocess
import sys

import flint
from flint import fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
N = 64
SEED = 20261206006401
IDENTIFIER = f"unitary-no-descent-64-seed-{SEED}"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2) + "\n")


def integer_rows(matrix):
    result = []
    for i in range(matrix.nrows()):
        row = []
        for j in range(matrix.ncols()):
            value = matrix[i, j]
            assert value.denominator == 1
            row.append(int(value.numerator))
        result.append(row)
    return result


def columns(matrix):
    return [[int(matrix[i, j]) for i in range(N)]
            for j in range(matrix.ncols())]


def rotate(word):
    return [-word[-1]] + word[:-1]


def main():
    freeze = json.loads((HERE / "freeze.json").read_text())
    assert freeze["seed"] == SEED and freeze["generation_started"] is False
    for path, expected in freeze["sha256"].items():
        assert sha(ROOT / path) == expected, f"frozen source changed: {path}"
    producer_hashes = {name: sha(HERE / name)
                       for name in ["produce.py", "native_basis.gp"]}
    completed = subprocess.run(
        ["gp", "-q", "-f", "-s", "600000000", str(HERE / "native_basis.gp")],
        check=True, capture_output=True, text=True,
    )
    assert not completed.stderr.strip(), completed.stderr
    lines = completed.stdout.strip().splitlines()
    assert len(lines) == 2 and lines[0].startswith("PARI_VERSION ")
    native = json.loads(lines[1])
    denominator = native["basis_denominator"]
    numerator = fmpz_mat(native["basis_numerator"])
    T = fmpq_mat(numerator) / denominator

    eye = [[int(i == j) for j in range(N)] for i in range(N)]
    scramble = [row[:] for row in eye]
    for k in range(8 * N):
        digest = hashlib.sha256(
            f"no-descent-64-v1|{SEED}|{k}".encode("ascii")
        ).digest()
        i = int.from_bytes(digest[:8], "big") % N
        j0 = int.from_bytes(digest[8:16], "big") % (N - 1)
        j = j0 if j0 < i else j0 + 1
        epsilon = 1 if digest[16] % 2 == 0 else -1
        for row in scramble:
            row[j] += epsilon * row[i]
    S = fmpz_mat(scramble)
    assert S.det() == 1
    coefficient_action = [[0] * N for _ in range(N)]
    for j in range(N - 1):
        coefficient_action[j + 1][j] = 1
    coefficient_action[0][N - 1] = -1
    C = fmpq_mat(coefficient_action)
    B = T * fmpq_mat(S)
    assert B.det() != 0
    inverse_B = B.inv()
    G = B.transpose() * B
    J = inverse_B * C * B
    G_rows, J_rows = integer_rows(G), integer_rows(J)
    assert G == G.transpose() and G.det() == 1
    assert J ** N == -fmpq_mat(eye)
    assert J.transpose() * G * J == G
    assert B * J == C * B

    polynomials = [
        {0: -1, 6: 1, 21: -1, 53: -1},
        {0: -1, 7: 1, 30: 1, 40: -1},
    ]
    physical_words = []
    for polynomial in polynomials:
        word = [polynomial.get(j, 0) for j in range(N)]
        for _ in range(2 * N):
            physical_words.append(word)
            word = rotate(word)
    assert len(physical_words) == len(set(map(tuple, physical_words))) == 256
    physical = fmpq_mat([[word[i] for word in physical_words] for i in range(N)])
    written = fmpq_mat(integer_rows(inverse_B * physical))
    assert B * written == physical
    assert len(set(map(tuple, columns(written)))) == 256
    for j in range(written.ncols()):
        word = fmpq_mat([[written[i, j]] for i in range(N)])
        assert (word.transpose() * G * word)[0, 0] == 4
        assert sum(x * x for x in physical_words[j]) == 4
    for orbit in range(2):
        for j in range(2 * N):
            k = orbit * 2 * N + j
            next_k = orbit * 2 * N + (j + 1) % (2 * N)
            column = fmpq_mat([[written[i, k]] for i in range(N)])
            next_column = fmpq_mat([[written[i, next_k]] for i in range(N)])
            assert J * column == next_column

    archive = (HERE.parent / "half-class-coupling-replay/check.out").read_text()
    assert "FE cutoff 4 denominator 66049" in archive
    assert "  signed 1 0 0 0 256" in archive

    write_json("input.json", {"id": IDENTIFIER, "G": G_rows, "J": J_rows})
    write_json("verification-only.json", {
        "author": "Alexander Kolpakov",
        "warning": "Verification only. Do not supply this file to the solver.",
        "basis_convention": "Columns; coefficient order 1,X,...,X^63; B=T*S.",
        "prime": 257, "roots": [9, 248, 200, 57],
        "product_valuations": [2, 0, -2, 0],
        **native,
        "scramble": scramble,
        "coefficient_action": coefficient_action,
        "reference_polynomials": [{str(k): v for k, v in p.items()} for p in polynomials],
        "signed_minima_original_written_coordinates": columns(written),
        "shell_order": "First polynomial, then second; each J^k for k=0,...,127.",
        "completeness_reference": "../half-class-coupling-replay/check.out and RESULTS.md",
    })
    artifacts = ["PROTOCOL.md", "freeze.json", "produce.py", "native_basis.gp",
                 "input.json", "verification-only.json", "README.md"]
    write_json("manifest.json", {
        "author": "Alexander Kolpakov", "id": IDENTIFIER,
        "seed": SEED, "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "versions": {"python": sys.version, "python_flint": flint.__version__,
                     "pari": lines[0][len("PARI_VERSION "):], "platform": platform.platform()},
        "producer_sha256_at_start": producer_hashes,
        "frozen_sources": freeze["sha256"],
        "validation": {
            "public_keys_exactly_id_G_J": True, "dimension": N,
            "gram_integral_symmetric": True, "gram_determinant": 1,
            "positive_definite_certificate": "Exact G=B^t B with det(B) nonzero",
            "scramble_determinant": 1, "action_integral": True,
            "J_power_64_minus_identity": True, "J_preserves_G": True,
            "transport_identity_BJ_CB": True,
            "verified_distinct_signed_reference_words": 256,
            "each_reference_squared_energy": 4,
            "complete_signed_shell_size_from_archive": 256,
            "minimum_from_archive": 4,
            "determinant_scale_g": 1,
            "lower_bound_search_rerun": False,
            "LLL_SVP_or_qfminim_called": False,
            "max_G_entry_bits": max(abs(x).bit_length() for row in G_rows for x in row),
            "max_J_entry_bits": max(abs(x).bit_length() for row in J_rows for x in row),
        },
        "artifact_sha256": {name: sha(HERE / name) for name in artifacts},
    })
    names = artifacts + ["manifest.json"]
    (HERE / "SHA256SUMS").write_text(
        "".join(f"{sha(HERE / name)}  {name}\n" for name in names)
    )
    print(json.dumps({"id": IDENTIFIER, "input_sha256": sha(HERE / "input.json"),
                      "validation": json.loads((HERE / "manifest.json").read_text())["validation"]}, indent=2))


if __name__ == "__main__":
    main()
