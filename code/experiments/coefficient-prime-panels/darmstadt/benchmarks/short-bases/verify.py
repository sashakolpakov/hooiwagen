#!/usr/bin/env python3
"""Stdlib arithmetic/identity replay; imports the proved whole-four U ceilings."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def original_identity(row):
    """Stream the literal organizer HNF, without a stored square matrix."""
    n, seed = row["n"], row["seed"]
    P, r = int(row["P"], 16), int(row["root"], 16)
    require(n >= 4 and n & (n - 1) == 0, "not a dyadic rank >= 4")
    require(P > 1 and 0 < r < P and pow(r, n, P) == P - 1,
            "invalid dyadic evaluation root")
    h = hashlib.sha256()
    h.update(b"[")
    power = 1
    for i in range(n):
        first = P if i == 0 else (-power) % P
        # Every noninitial row evaluates to zero; the tail is an identity.
        require(i == 0 or (first + power) % P == 0, "row not in kernel")
        tail = " ".join("1" if j == i else "0" for j in range(1, n))
        h.update(("[" + str(first) + " " + tail + "]\n").encode("ascii"))
        power = (power * r) % P
    h.update(("]\n%d %d %d\n" % (n, 2 * n, seed)).encode("ascii"))
    h.update(("[1" + " 0" * (n - 1) + " 1]\n").encode("ascii"))
    require(h.hexdigest() == row["original_hnf_sha256"], "HNF digest mismatch")
    # Triangular determinant is exactly P. Evaluation is onto Z/P via 1.
    return P


def controls():
    """Exact low-rank checks for the two branches of the flag argument."""
    n = 8
    pivots = [Fraction(1)] * (n - 1) + [Fraction(1, 4)]
    # Z^8 + Z*(1,...,1)/2 has basis e_1,...,e_7,(1,...,1)/2.
    half_last_grade = sum(Fraction(1, 4) for _ in range(n))
    require(half_last_grade == Fraction(n, 4), "half-coset control")
    require(max(pivots) == 1, "GS control")
    product = Fraction(1)
    for value in pivots:
        product *= value
    require(product == Fraction(1, 4), "squared determinant control")
    # The h=1 branch retains a unit vector, including at i=1,2,3.
    for i in range(1, n + 1):
        require(1 <= max(Fraction(1), Fraction(i, 4)), "unit branch")
        for h in range(2, 9):
            cost = Fraction(1, h * h) + Fraction(i - 1, 4)
            require(cost <= Fraction(i, 4), "nonprimitive branch")
    return {"unit_branch": "PASS", "index_two_half_coset": "PASS",
            "scope": "Finite exact arithmetic controls, not formal proof or search"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--whole-four", type=Path,
                    help="Optional additional hash check against the original sibling package")
    args = ap.parse_args()
    cpu, wall = time.process_time(), time.perf_counter()
    upstream = read(HERE / "upstream.json")
    witness = HERE / "whole-four-checked.json"
    require(digest(witness) == upstream["upper_receipt_sha256"], "upper receipt changed")
    if args.whole_four:
        for file, key in [("checked.json", "upper_receipt_sha256"),
                          ("inputs.json", "upper_inputs_sha256"),
                          ("verify.py", "upper_verifier_sha256"),
                          ("README.md", "upper_README_sha256"),
                          ("SHA256SUMS", "upper_manifest_sha256")]:
            require(digest(args.whole_four / file) == upstream[key],
                    "whole-four changed: " + file)
    old = {v["rank"]: v for v in read(witness)}
    rows = read(HERE / "inputs.json")["cases"]
    require({(v["n"], v["seed"]) for v in rows} ==
            {(512, 0), (512, 1), (1024, 0), (1024, 1)}, "wrong case set")
    results = []
    for row in rows:
        case_cpu = time.process_time()
        n, seed = row["n"], row["seed"]
        U, B = row["first_squared_upper"], row["board_squared"]
        require(isinstance(U, int) and U > 0, "invalid squared U")
        require(old[n]["seed" + str(seed)][1] == U, "U differs from proved receipt")
        P = original_identity(row)
        # B is exactly floor(n^2 * P^(2/n)); no floating roots are used.
        require(pow(B, n // 2) <= pow(n, n) * P < pow(B + 1, n // 2),
                "organizer squared threshold mismatch")
        caps = [max(Fraction(U), Fraction(i * U, 4)) for i in range(1, n + 1)]
        cap = max(caps)
        require(cap.denominator == 1, "expected integral cap")
        cap = int(cap)
        require(cap == n * U // 4 == row["basis_squared_upper"], "basis cap mismatch")
        require(U < cap < B, "does not strictly qualify")
        results.append(dict(n=n, seed=seed, first_squared_upper=U,
                            basis_squared_upper=cap, board_squared=B,
                            strict_margin=B-cap, original_hnf_sha256=row["original_hnf_sha256"],
                            basis_to_U_factor=n//4,
                            identity_and_arithmetic_cpu=time.process_time()-case_cpu))
    result = {
        "scope": "Four literal HNF identities and exact basis-cap arithmetic; "
                 "U is imported from the proved whole-four packing receipt. "
                 "No short word, saturated flag or basis is acquired.",
        "results": results, "controls": controls(),
        "optional_source_package_checked": args.whole_four is not None,
        "input_sha256": digest(HERE / "inputs.json"),
        "upper_receipt_sha256": digest(witness),
        "verifier_sha256": digest(Path(__file__)),
        "python": sys.version.split()[0],
        "cpu_seconds": time.process_time()-cpu,
        "wall_seconds": time.perf_counter()-wall,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
