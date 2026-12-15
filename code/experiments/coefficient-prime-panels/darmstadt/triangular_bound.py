"""Bound the full rank-256 closed-ball enumeration on the two archived row bases."""

import argparse
import gzip
import hashlib
import json
import re
import subprocess
import time
from math import factorial
from pathlib import Path

from flint import arb, ctx, fmpz_mat

from cofactors import INPUT_DIGEST, original_prime


HERE = Path(__file__).resolve().parent
RANK = 256
CAP = 33_499_932
GSO_SCALE = 1024
BASIS_FILES = ("hnf-bkz40.fplll.gz", "jia-bkz24.fplll.gz")


def squared_gso_bounds(instance, basis, helper):
    prime, root = original_prime(instance)
    # Blichfeldt gives mu <= (2/pi) (129! P)^(1/128). The squared norm is integral.
    packing_bound = 2 * arb(factorial(129) * prime).root(128) / arb.pi()
    assert packing_bound.floor().unique_fmpz() == CAP

    with gzip.open(basis, "rb") as stream:
        raw = stream.read()
    rows = [list(map(int, re.findall(rb"-?\d+", row)))
            for row in re.findall(rb"\[([^\[\]]+)\]", raw)]
    assert len(rows) == RANK and all(len(row) == RANK for row in rows)
    powers = [pow(root, j, prime) for j in range(RANK)]
    assert all(sum(x * p for x, p in zip(row, powers)) % prime == 0 for row in rows)
    matrix = fmpz_mat(rows)
    assert abs(matrix.det()) == prime  # Inclusion with the same index gives equality.
    gram = matrix * matrix.transpose()
    assert all(abs(x) < 2**60 for x in gram)  # Exact conversion to signed 64-bit long.
    data = "\n".join(" ".join(map(str, row)) for row in gram.tolist())
    run = subprocess.run([helper], input=data, capture_output=True, text=True, check=True)
    lengths = list(map(int, run.stdout.split()))
    assert len(lengths) == RANK and min(lengths) >= 1
    return lengths, int(run.stderr), hashlib.sha256(raw).hexdigest()


def log_theta_upper(u, pi):
    # Poisson summation moves to the faster-decaying series when u < pi.
    adjustment = arb(0)
    if u < pi:
        adjustment = (pi / u).log() / 2
        u = pi**2 / u
    # For a positive integer j, j^2 >= 1 + 3(j-1).
    return adjustment + (1 + 2 * (-u).exp() / (1 - (-3 * u).exp())).log()


def theta_products(lengths, scale, cap):
    """Certified suffix-tree bounds when d_j >= lengths[j]/scale."""
    pi = arb.pi()
    log_two = arb(2).log()
    best = [None] * RANK
    temperatures = [None] * RANK
    for k in range(1, RANK + 1):
        log_sum = arb(k)  # t B, for t = k/B
        for j in reversed(range(RANK)):
            log_sum += log_theta_upper(arb(k * lengths[j]) / (scale * cap), pi)
            candidate = log_sum / log_two
            if best[j] is None or candidate < best[j]:
                best[j] = candidate
                temperatures[j] = k
    total = 1 + sum((x * log_two).exp() for x in best)  # The extra node is the root.
    total_log = total.log() / log_two
    total_bits = int(total_log.upper().ceil().unique_fmpz())
    leaf_bits = int(best[0].upper().ceil().unique_fmpz())
    assert total < arb(2)**total_bits and best[0] < leaf_bits
    return {
        "depth_temperature_k": temperatures,
        "leaf_count_log2_upper": str(best[0]), "leaf_count_less_than_2_to": leaf_bits,
        "total_node_count_log2_upper": str(total_log), "total_nodes_less_than_2_to": total_bits,
    }


def certify(instance, basis, helper, cap=CAP):
    start = time.monotonic()
    lengths, precision, digest = squared_gso_bounds(instance, basis, helper)
    return {
        "official_sha256": INPUT_DIGEST, "basis_sha256": digest, "cap": cap,
        "n": RANK, "cholesky_precision_bits": precision, "gso_scale": GSO_SCALE,
        "gso_lower_numerators": lengths, **theta_products(lengths, GSO_SCALE, cap),
        "lattice_search_calls": 0, "wall_arithmetic_seconds": round(time.monotonic() - start, 4),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path, help="official rank-256 seed-zero HNF")
    parser.add_argument("helper", type=Path, help="compiled triangular_cholesky executable")
    parser.add_argument("--cap", type=int, default=CAP, help="squared radius (default: the original packing benchmark)")
    args = parser.parse_args()
    if not 0 < args.cap <= CAP:
        parser.error(f"choose a positive cap at or below {CAP}")
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 128
    results = {name: certify(args.instance, HERE / name, args.helper.resolve(), args.cap) for name in BASIS_FILES}
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
