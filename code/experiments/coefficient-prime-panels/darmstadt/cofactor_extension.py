"""Replay the Darmstadt lower bound from the official rank-256 input, including the degree-64 test."""

import argparse
import hashlib
import json
import math
import platform
import re
import time
from pathlib import Path

from cofactors import HERE, INPUT_DIGEST, ceil_root, class_scan, collect, original_prime


def candidate_norms(low, high):
    """Independently enumerate odd prime-ideal norms in the given interval."""
    sieve = bytearray([1]) * (high + 1)
    sieve[:2] = bytes(2)
    for p in range(2, math.isqrt(high) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes((high - p * p) // p + 1)
    norms = {p for p in range(1, high + 1, 512) if low < p and sieve[p]}
    for p in range(3, math.isqrt(high) + 1, 2):
        if not sieve[p]:
            continue
        degree = 1
        while pow(p, degree, 512) != 1:
            degree *= 2
        if degree > 1 and low < p**degree <= high:
            norms.add(p**degree)
    return sorted(norms)


def check_range(lines, low, high):
    tested = [int(l.split()[1]) for l in lines if l.startswith("ROW ")]
    if tested != candidate_norms(low, high):
        raise ValueError("Incomplete prime-power norm inventory")
    return len(tested)


def class_orientations(lines, candidate):
    """Read exactly the surviving top-root exponents and root from the PARI calculation."""
    joins = [l for l in lines if l.startswith(f"JOIN {candidate} ")]
    roots = [l for l in lines if l.startswith(f"ROOT {candidate} ")]
    if len(roots) != 1 or len(joins) != 1:
        raise ValueError(
            "Expected a fully split candidate with a certified orientation list"
        )
    data = re.fullmatch(r"JOIN (\d+) (\d+) (\d+) (\d+) (\d+) (\[[0-9, ]*\])", joins[0])
    if data is None:
        raise ValueError("Malformed orientation list")
    survivors = json.loads(data[6])
    root = int(roots[0].split()[2])
    if (
        not survivors
        or len(set(survivors)) != len(survivors)
        or len(survivors) != int(data[5])
        or not all(0 < e < 512 and e % 2 for e in survivors)
        or pow(root, 256, candidate) != candidate - 1
    ):
        raise ValueError("Invalid top-root data")
    return root, sorted(survivors)


def permitted_orientations(target, multiplier, order):
    """Group top root exponents by the base-ideal class they require."""
    by_class = {}
    for e in range(128):
        for sign in (-1, 1):
            exponent = sign * pow(5, e, 512) % 512
            label = -sign * target * pow(multiplier, e, order) % order
            by_class.setdefault(label, set()).add(exponent)
    return by_class


def verify_window_joins(lines):
    """Check all 256 simultaneous orientations for each first-screen survivor."""
    headers = [line for line in lines if line.startswith(("TARGET ", "SECOND "))]
    if headers != ["TARGET 4012 16884", "SECOND 6 14"]:
        raise ValueError("Unexpected projected target class or Galois action")
    first = permitted_orientations(4012, 16884, 21121)
    second = permitted_orientations(6, 14, 17)
    reported = {}
    for line in lines:
        if line.startswith("JOIN "):
            _, norm, label, count32, count16, common, winners = line.split(maxsplit=6)
            if int(norm) in reported or int(common) != 0 or json.loads(winners):
                raise ValueError("Duplicate join or unresolved cofactor orientation")
            reported[int(norm)] = (int(label), int(count32), int(count16))
    checked = []
    for line in lines:
        if not line.startswith("ROW "):
            continue
        norm, prime, degree, _, label32, hit = map(int, line.split()[1:])
        if norm != prime or degree != 1 or hit != 0:
            raise ValueError("Expected a completely split, excluded candidate")
        match32 = first.get(label32, set())
        if not match32:
            continue
        label16, count32, count16 = reported.pop(norm)
        match16 = second.get(label16, set())
        if (len(match32), len(match16)) != (count32, count16) or match32 & match16:
            raise ValueError("Inconsistent joint orientation count")
        checked.append({
            "norm": norm, "degree32_label": label32, "degree16_label": label16,
            "degree32_count": count32, "degree16_count": count16, "joint_count": 0,
        })
    if reported:
        raise ValueError("Unexpected join at a rejected or untested prime")
    return checked


def incremental_window(instance, rows):
    """Extend the existing certificate through 20 million to a cutoff of 25 million."""
    low, high = 20_000_000, 25_000_000
    start = time.monotonic()
    prime, root = original_prime(instance)
    before_scan = time.monotonic()
    lines, _, _ = class_scan(prime, root, high, after=low)
    after_scan = time.monotonic()
    transcript = "\n".join(lines) + "\n"
    if rows:
        rows.write_text(transcript)
    summary = collect(lines, prime, high)
    if summary["first_remaining_cofactor_norm_within_ceiling"] is not None:
        raise ValueError("Unexcluded cofactor in the new window")
    count = check_range(lines, low, high)
    joins = verify_window_joins(lines)
    return {
        "official_sha256": INPUT_DIGEST,
        "class_script_sha256": hashlib.sha256((HERE / "verify.gp").read_bytes()).hexdigest(),
        "prior_certified_through": low, "new_interval_end_inclusive": high,
        "candidate_count": count, "degree32_rejections": count - len(joins),
        "orientation_joins": joins, "degree64_calls": 0,
        "first_unexcluded_in_interval": None,
        "cofactor_norm_lower": high + 1, "squared_minimum_lower": ceil_root((high + 1) * prime, 128),
        "transcript_sha256": hashlib.sha256(transcript.encode()).hexdigest(),
        "class_scan_seconds": round(after_scan - before_scan, 3),
        "incremental_seconds": round(time.monotonic() - start, 3), "platform": platform.platform(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument(
        "--rows", type=Path, help="save every GP phase transcript from this run"
    )
    parser.add_argument(
        "--from-20m", action="store_true",
        help="use the prior 20-million cutoff and check only (20,000,000, 25,000,000]",
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if args.from_20m:
        print(json.dumps(incremental_window(args.instance, args.rows), indent=2))
        return
    from cofactor_unit_ball import verify_orientation

    start = time.monotonic()
    prime, root = original_prime(args.instance)
    ceiling = 20_000_000
    lines, _, _ = class_scan(prime, root, ceiling)
    if args.rows:
        args.rows.write_text("\n".join(lines) + "\n")
    initial = collect(lines, prime, ceiling)
    p = initial["first_remaining_cofactor_norm_within_ceiling"]
    if p != 17_049_089:
        raise ValueError("The class screen did not reach the certified candidate")
    check_range(lines, 0, p)
    primitive, exponents = class_orientations(lines, p)
    class_end = time.monotonic()
    tests = []
    for e in sorted({v % 256 for v in exponents}):
        tests.append(verify_orientation(prime, root, p, pow(primitive, e, p), e))
    if any(result["nonzero_count"] for result in tests):
        raise ValueError("A degree-64 unit ball contains a nonzero vector")

    enum_end = time.monotonic()
    following, _, _ = class_scan(prime, root, ceiling, after=p)
    if args.rows:
        with args.rows.open("a") as stream:
            stream.write("\n".join(following) + "\n")
    continued = collect(following, prime, ceiling)
    if continued["first_remaining_cofactor_norm_within_ceiling"] is not None:
        raise ValueError("An additional cofactor survived in the continuation")
    count = check_range(following, p, ceiling)
    finished = time.monotonic()
    result = {
        "official_sha256": INPUT_DIGEST,
        "class_script_sha256": hashlib.sha256(
            (HERE / "verify.gp").read_bytes()
        ).hexdigest(),
        "first_screen": initial,
        "primitive_512th_root": primitive,
        "surviving_exponents": exponents,
        "contractions": tests,
        "continuation_start_exclusive": p,
        "continuation_end_inclusive": ceiling,
        "continuation_rows": count,
        "continuation_rows_sha256": continued["candidates_sha256"],
        "cofactor_norm_lower": ceiling + 1,
        "squared_minimum_lower": ceil_root((ceiling + 1) * prime, 128),
        "first_screen_seconds": round(class_end - start, 3),
        "replay_contractions_seconds": round(enum_end - class_end, 3),
        "continuation_seconds": round(finished - enum_end, 3),
        "end_to_end_seconds": round(finished - start, 3),
        "platform": platform.platform(),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
