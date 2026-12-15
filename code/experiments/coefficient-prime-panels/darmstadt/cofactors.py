"""Replay the cofactor search on the official Darmstadt rank-256 input with PARI/GP."""

import argparse
import hashlib
import json
import platform
import re
import subprocess
import time
from pathlib import Path


HERE = Path(__file__).resolve().parent
INPUT_DIGEST = "c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71"


def original_prime(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != INPUT_DIGEST:
        raise ValueError("Unexpected challenge member")
    lines = raw.splitlines()
    assert len(lines) == 259 and lines[257].split() == [b"256", b"512", b"0"]
    vals = lambda s: [int(x) for x in re.findall(rb"-?\d+", s)]
    assert vals(lines[258]) == [1] + [0] * 255 + [1]
    rows = [vals(line) for line in lines[:256]]
    prime, root = rows[0][0], -rows[1][0] % rows[0][0]
    assert prime % 512 == 1 and pow(root, 256, prime) == prime - 1
    for i, row in enumerate(rows):
        assert len(row) == 256
        assert row[0] == (prime if i == 0 else -pow(root, i, prime) % prime)
        assert all(v == int(i == j) for j, v in enumerate(row[1:], 1))
    return prime, root


def ceil_root(x, k):
    lo, hi = 0, 1 << ((x.bit_length() + k - 1) // k)
    while hi - lo > 1:
        middle = (hi + lo) // 2
        if middle ** k < x:
            lo = middle
        else:
            hi = middle
    assert lo ** k < x <= hi ** k
    return hi


def collect(lines, prime, bound):
    """Require an authenticated run with explicit completion and consistent counts."""
    if not lines[-1].startswith("DONE "):
        raise ValueError("Incomplete cofactor search")
    targets = [int(line.split()[1]) for line in lines if line.startswith(("TARGET ", "SECOND "))]
    if len(targets) != 2 or not any(targets):
        raise ValueError("A nontrivial projected class is required to exclude purely dyadic cofactors")
    (count, compatible) = map(int, lines[-1].split()[1:])
    candidates = [tuple(map(int, line.split()[1:])) for line in lines if line.startswith("ROW ")]
    joins = [line for line in lines if line.startswith("JOIN ")]
    assert count == len(candidates) and candidates
    assert [r[0] for r in candidates] == sorted({r[0] for r in candidates})
    assert all(Q == p**f and f % d == 0 and Q <= bound for Q,p,f,d,_,_ in candidates)
    assert all(hit == 0 for *_,hit in candidates[:-1])
    assert (candidates[-1][-1] != 0) == (compatible != 0)
    if compatible:
        assert compatible == candidates[-1][0]
    cofactor_floor = compatible or bound + 1
    return {
        "official_sha256": INPUT_DIGEST,
        "candidate_norm_ceiling": bound,
        "initial_only_degree32_survivor": int(joins[0].split()[1]) if joins else None,
        "checked_prime_power_norms": count,
        "joint_orientation_tests": joins,
        "first_remaining_cofactor_norm_within_ceiling": compatible or None,
        "cofactor_norm_lower": cofactor_floor,
        "squared_minimum_lower": ceil_root(cofactor_floor*prime, 128),
        "candidates_sha256": hashlib.sha256(
            "\n".join(line for line in lines if line.startswith("ROW ")).encode()
        ).hexdigest(),
    }


def class_scan(prime, root, bound, after=0, timeout=600):
    body = (HERE/"verify.gp").read_text()
    header = f"""default(parisizemax,1200000000);
default(parisize,200000000);
pp={prime}; aa={root}; bound={bound}; after_norm={after};
if(!isprime(pp), error("original index must be prime"));
print("PRIME verified");
"""
    run = subprocess.run(["gp", "-fq"], input=header + body, text=True,
                         capture_output=True, timeout=timeout, check=True)
    errors = [s for s in run.stderr.splitlines() if s.strip() and "Warning:" not in s]
    if errors:
        raise RuntimeError("\n".join(errors))
    lines = run.stdout.strip().splitlines()
    assert "PRIME verified" in lines
    order_rows = [s.split()[1:] for s in lines if s.startswith("ORDER ")]
    assert len(order_rows) == 1
    h, auxiliary, residue = map(int, order_rows[0])
    assert (h, auxiliary) == (21121, 5406977) and 1 < residue < auxiliary
    assert any(s.startswith("TARGET ") for s in lines)
    if not any(s.startswith("SECOND ") for s in lines):
        raise RuntimeError("Missing second field")
    return lines, h, residue


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("--bound", type=int, default=20_000_000)
    parser.add_argument("--rows", type=Path, help="save exact PARI transcript")
    parser.add_argument("--timeout", type=int, default=600)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if not 7681 <= args.bound < 7681**2:
        raise ValueError("This benchmark handles at most one odd prime factor")
    start = time.monotonic()
    prime, root = original_prime(args.instance)
    lines, h, residue = class_scan(prime, root, args.bound, timeout=args.timeout)
    result = collect(lines, prime, args.bound)
    result.update(certified_generator_order=h, auxiliary_nonpower_residue=residue,
                  elapsed_seconds=round(time.monotonic()-start, 3),
                  platform=platform.platform(),
                  gp_sha256=hashlib.sha256((HERE/"verify.gp").read_bytes()).hexdigest())
    if args.rows:
        args.rows.write_text("\n".join(lines) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
