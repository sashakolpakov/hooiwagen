#!/usr/bin/env python3
"""Fresh finite control. Never import an old optimizer or claim quantum execution."""
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def coordinate(vector, step, moduli, counts):
    """Solve k*step=vector in explicit product coordinates via generalized CRT."""
    residue, modulus = 0, 1
    for value, charge, base in zip(vector, step, moduli):
        counts["linear_congruences"] += 1
        divisor = math.gcd(charge, base)
        if value % divisor:
            return None
        period = base // divisor
        local = (value // divisor) * pow(charge // divisor, -1, period) % period if period > 1 else 0
        overlap = math.gcd(modulus, period)
        difference = local - residue
        if difference % overlap:
            return None
        reduced_period = period // overlap
        factor = (difference // overlap) * pow(modulus // overlap, -1, reduced_period) % reduced_period if reduced_period > 1 else 0
        residue += modulus * factor
        modulus *= reduced_period
        residue %= modulus
        counts["crt_merges"] += 1
    return residue, modulus


def order(charge, moduli):
    return math.lcm(*(base // math.gcd(value, base) for value, base in zip(charge, moduli)))


def invert(target, moduli, lengths, charges, holes, hole_set, counts):
    """The decoder sees no enumerated tuple map or full group list."""
    counts["targets"] += 1
    if target in hole_set:
        counts["hole_exclusions"] += 1
        return None
    answer = []
    for length, charge in zip(lengths, charges):
        if length == 1:
            answer.append(0)
            continue
        orbit_order = order(charge, moduli)
        assert math.gcd(length, orbit_order) == 1
        inverse_length = pow(length, -1, orbit_order)
        step = tuple(length * c % m for c, m in zip(charge, moduli))
        impulses = {}
        in_coset = 0
        for hole in holes:
            counts["hole_coordinate_trials"] += 1
            difference = tuple((a - b) % m for a, b, m in zip(hole, target, moduli))
            result = coordinate(difference, step, moduli, counts)
            if result is None:
                continue
            position, period = result
            assert period == orbit_order
            in_coset += 1
            impulses[position] = impulses.get(position, 0) - 1
            other = (position + inverse_length) % orbit_order
            impulses[other] = impulses.get(other, 0) + 1
            counts["impulse_insertions"] += 2
        assert in_coset > 0 and (orbit_order - in_coset) % length == 0
        mass = (orbit_order - in_coset) // length
        numerator = mass - sum((orbit_order - position) * delta for position, delta in impulses.items() if position)
        assert numerator % orbit_order == 0
        initial = numerator // orbit_order
        candidates = []
        for digit in range(length):
            counts["digit_queries"] += 1
            position = (-inverse_length * digit) % orbit_order
            value = initial
            for impulse_position, delta in impulses.items():
                counts["impulse_query_terms"] += 1
                if 0 < impulse_position <= position:
                    value += delta
            assert value in (0, 1)
            if value:
                candidates.append(digit)
        assert len(candidates) == 1
        answer.append(candidates[0])
    answer = tuple(answer)
    reconstructed = tuple(sum(a * g[j] for a, g in zip(answer, charges)) % m for j, m in enumerate(moduli))
    assert reconstructed == target
    counts["verified_positive_tuples"] += 1
    return answer


def reference_map(case):
    """Independent tiny oracle: direct sum of every written digit tuple."""
    mapping = {}
    tuple_count = 0
    collisions = 0
    for digits in itertools.product(*(range(length) for length in case["lengths"])):
        tuple_count += 1
        value = [0] * len(case["moduli"])
        for digit, charge in zip(digits, case["charges"]):
            for component, base in enumerate(case["moduli"]):
                for _ in range(digit):
                    value[component] = (value[component] + charge[component]) % base
        value = tuple(value)
        if value in mapping:
            collisions += 1
        else:
            mapping[value] = digits
    return mapping, tuple_count, collisions


def main():
    started = time.perf_counter()
    destination = HERE / "result.json"
    if destination.exists():
        raise RuntimeError("This control is sealed; refusing a rerun.")
    frozen = json.loads((HERE / "freeze.json").read_text())
    for name, digest in frozen["sha256"].items():
        assert sha(HERE / name) == digest, name
    protocol = json.loads((HERE / "protocol.json").read_text())
    rows = []
    for case in protocol["cases"]:
        reference, tuples, collisions = reference_map(case)
        groups = list(itertools.product(*(range(base) for base in case["moduli"])))
        holes = [target for target in groups if target not in reference]
        row = {"name": case["name"], "group_size": len(groups), "box_size": tuples,
               "control_oracle_tuple_visits": tuples, "control_oracle_group_visits": len(groups),
               "distinct_images": len(reference), "collisions": collisions, "holes": holes}
        if collisions:
            row["status"] = "UNSUPPORTED_NONINJECTIVE"
        elif any(length > 1 and math.gcd(length, order(charge, case["moduli"])) != 1
                 for length, charge in zip(case["lengths"], case["charges"])):
            row["status"] = "UNSUPPORTED_GCD"
        else:
            counters = {key: 0 for key in ("targets", "hole_exclusions", "linear_congruences", "crt_merges",
                        "hole_coordinate_trials", "impulse_insertions", "digit_queries", "impulse_query_terms", "verified_positive_tuples")}
            target_records = []
            hole_set = set(holes)
            for target in groups:
                answer = invert(target, case["moduli"], case["lengths"], case["charges"], holes, hole_set, counters)
                assert answer == reference.get(target), (case["name"], target, answer, reference.get(target))
                target_records.append({"target": target, "answer": answer})
            row.update(status="PASS", counts=counters, target_records=target_records)
        assert row["status"] == case.get("expected_status", "PASS")
        rows.append(row)
        assert time.perf_counter() - started < protocol["run_limit_seconds"]
    report = {"status": "PASS", "scope": protocol["purpose"], "freeze_sha256": sha(HERE / "freeze.json"),
              "source_sha256": frozen["sha256"], "cases": rows,
              "supported_cases": sum(row["status"] == "PASS" for row in rows),
              "unsupported_cases": sum(row["status"] != "PASS" for row in rows),
              "targets_compared": sum(row.get("counts", {}).get("targets", 0) for row in rows),
              "wall_seconds": time.perf_counter() - started}
    temporary = HERE / "result.tmp.json"
    temporary.write_text(json.dumps(report, indent=2) + "\n")
    temporary.replace(destination)
    print(json.dumps({key: report[key] for key in ("status", "supported_cases", "unsupported_cases", "targets_compared", "wall_seconds")}))


if __name__ == "__main__":
    main()
