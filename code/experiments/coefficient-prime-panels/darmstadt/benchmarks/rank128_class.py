"""Verify the 49 cofactor exclusions on the official rank-128 seed-zero instance."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys

from rank128 import HNF_SHA256

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cofactors import ceil_root

LIMIT = 257**2 - 1
ORDER = 21_121
HEADERS = ["PRIME verified", "ORDER 21121 5406977 3871224", "TARGET 10086 16884", "SECOND 4 14"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_index_root(path):
    raw = path.read_bytes()
    if sha(raw) != HNF_SHA256:
        raise ValueError("Unexpected official rank-128 HNF")
    rows = [[int(s) for s in re.findall(rb"-?\d+", line)] for line in raw.splitlines()[:128]]
    index = rows[0][0]
    root = -rows[1][0] % index
    assert pow(root, 128, index) == index - 1 and index % 256 == 1
    for i, row in enumerate(rows):
        assert row == [index if i == 0 else -pow(root, i, index) % index] + [int(j == i) for j in range(1, 128)]
    return index, root


def class_program(index, root, receipt):
    source = (HERE.parent / "verify.gp").read_bytes()
    assert sha(source) == receipt["parent_gp_sha256"]
    # Keep the two tested subfields unchanged and replace only their embeddings
    # into the top field, the top field's residue arithmetic and its norm cutoff.
    body = source.decode()
    for old, new in (("Mod(aa,pp)^4-Mod(aa,pp)^(-4)", "Mod(aa,pp)^2-Mod(aa,pp)^(-2)"),
                     ("Mod(aa,pp)^8-Mod(aa,pp)^(-8)", "Mod(aa,pp)^4-Mod(aa,pp)^(-4)"),
                     ("7681^2", "257^2"), ("512", "256"),
                     ("for(e=0,127,", "for(e=0,63,"), ("toproot^4!=rt", "toproot^2!=rt")):
        body = body.replace(old, new)
    header = (f"default(parisizemax,1200000000);\ndefault(parisize,200000000);\n"
              f"pp={index};aa={root};bound={LIMIT};after_norm=0;\n"
              'if(!isprime(pp),error("P"));\nprint("PRIME verified");\n')
    program = (header + body).encode()
    assert sha(program) == receipt["rank128_gp_sha256"]
    return program


def inventory():
    def prime(n):
        return n > 1 and all(n % j for j in range(2, math.isqrt(n) + 1))

    split = [(p, p, 1) for p in range(1, LIMIT+1, 256) if prime(p)]
    for p in range(3, math.isqrt(LIMIT) + 1, 2):
        if prime(p):
            degree = next(j for j in (1, 2, 4, 8, 16, 32, 64) if pow(p, j, 256) == 1)
            if degree > 1 and p**degree <= LIMIT:
                split.append((p**degree, p, degree))
    return sorted(split)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("--recompute", action="store_true", help="rerun the certified class labels with PARI/GP")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    index, root = read_index_root(args.instance)
    receipt = json.loads((HERE / "rank128-class.json").read_text())
    assert receipt["official_sha256"] == HNF_SHA256 and receipt["cofactor_norm_ceiling"] == LIMIT
    program = class_program(index, root, receipt)
    lines = receipt["transcript"]
    assert sha(("\n".join(lines) + "\n").encode()) == receipt["transcript_sha256"]
    if args.recompute:
        gp = subprocess.run(["gp", "-fq"], input=program, capture_output=True, check=True)
        if any("Warning:" not in line for line in gp.stderr.decode().splitlines()) or gp.stdout.decode().splitlines() != lines:
            raise ValueError("PARI did not reproduce the stored class transcript")
    cases = inventory()
    assert cases[0][0] == 257 and len(cases) == 49 and lines[:4] == HEADERS
    assert len(lines) == len(cases) + 5 and lines[-1] == "DONE 49 0"
    # Multiplication by 16884 realizes the order-32 Galois action. Its orbit
    # also includes the sign change, since its sixteenth power equals -1.
    actions = {pow(16884, e, ORDER) for e in range(32)}
    assert len(actions) == 32 and pow(16884, 16, ORDER) == ORDER-1
    for line, case in zip(lines[4:-1], cases):
        mark, norm, p, degree, subdegree, label, hit = line.split()
        assert mark == "ROW" and tuple(map(int, (norm, p, degree))) == case and hit == "0"
        _, p, degree = case
        expected = next(e for e in (1, 2, 4, 8, 16, 32) if pow(p, e, 128) in (1, 63))
        assert expected == int(subdegree) and degree % expected == 0 and 0 <= int(label) < ORDER
        transferred = int(label) * (degree // expected)
        assert all((10086 + a*transferred) % ORDER for a in actions)
    lower = ceil_root(index * (LIMIT + 1), 64)
    assert lower == receipt["squared_minimum_lower"] == 1_237_532
    print(f"All {len(cases)} odd prime-ideal norms through {LIMIT:,} are excluded in degree 32.")
    print(f"Cofactor norm at least {LIMIT+1:,}; original squared norm at least {lower:,}.")


if __name__ == "__main__":
    main()
