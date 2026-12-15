"""Verify the class screen after 25 million, optionally reconstructing all labels with PARI."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cofactors import INPUT_DIGEST, ceil_root, class_scan, original_prime
from cofactor_extension import candidate_norms, permitted_orientations

BASE = 25_000_000
REQUEST = 35_000_000
ORDER = 21_121
HEADERS = ["PRIME verified", "ORDER 21121 5406977 3871224", "TARGET 4012 16884", "SECOND 6 14"]


def require(test, message):
    if not test:
        raise ValueError(message)


def residue_degree(p, modulus, stabilizer):
    value = p % modulus
    degree = 1
    while value not in stabilizer and degree <= 128:
        value = value * value % modulus
        degree *= 2
    require(value in stabilizer, "Invalid residue degree")
    return degree


def audit_phase(lines, low, high, claimed_complete):
    require(BASE <= low < high <= REQUEST < 7681**2 and lines[:4] == HEADERS,
            "Unexpected field labels, ceiling or start")
    first = permitted_orientations(4012, 16884, ORDER)
    second = permitted_orientations(6, 14, 17)
    rows = []
    joins = []
    pending = {}
    root = None
    done = None
    survivor = 0
    for line in lines[len(HEADERS):]:
        require(done is None, "Record after completion")
        fields = line.split()
        if fields[0] == "JOIN":
            _, norm, label, n32, n16, count, exponents = line.split(maxsplit=6)
            require(not pending and root is None and not survivor, "Misplaced join")
            pending = {"norm": int(norm), "label": int(label), "n32": int(n32),
                       "n16": int(n16), "count": int(count), "exponents": json.loads(exponents)}
        elif fields[0] == "ROOT":
            _, norm, value = fields
            require(pending and int(norm) == pending["norm"] and root is None, "Misplaced root")
            root = int(value)
        elif fields[0] == "ROW":
            norm, p, degree, subdegree, label, hit = map(int, fields[1:])
            require(not survivor and degree == residue_degree(p, 512, (1,))
                    and subdegree == residue_degree(p, 128, (1, 63)) and norm == p**degree and 0 <= label < ORDER,
                    "Invalid class row")
            possibilities = first.get(label * (degree // subdegree) % ORDER, set())
            if degree == 1 and possibilities:
                require(pending and pending["norm"] == norm and 0 <= pending["label"] < 17,
                        "Missing split-prime join")
                sites = second.get(pending["label"], set())
                common = possibilities & sites
                require((len(possibilities), len(sites), len(common)) ==
                        (pending["n32"], pending["n16"], pending["count"])
                        and sorted(common) == sorted(pending["exponents"]),
                        "Inconsistent simultaneous orientation list")
                require((root is None) == (not common), "Missing or redundant root")
                if common:
                    require(1 < root < p and pow(root, 256, p) == p - 1, "Invalid top root")
                joins.append(pending)
                possibilities = common
            else:
                require(not pending and root is None, "Join on an ineligible row")
            require(hit in (0, 1) and bool(hit) == bool(possibilities), "Inconsistent exclusion")
            survivor = norm if hit else 0
            rows.append(norm)
            pending, root = {}, None
        elif fields[0] == "DONE":
            done = tuple(map(int, fields[1:]))
            require(done == (len(rows), survivor), "Inconsistent completion")
        else:
            raise ValueError("Unknown transcript row")
    require(rows and not pending and root is None and (done is not None) == claimed_complete,
            "Incomplete final row or wrong completion flag")
    end = survivor or (high if claimed_complete else rows[-1])
    require(rows == candidate_norms(low, end), "Prime-power inventory differs")
    require(len(rows) == len(set(rows)) and rows[-1] <= high, "Out-of-range row")
    return {"excluded_through": survivor - 1 if survivor else end,
            "tested_through": end, "checked_rows": len(rows), "joins": joins,
            "first_unexcluded": survivor or None}


def verified(instance, receipt, recompute, timeout):
    prime, root = original_prime(instance)
    gp_hash = hashlib.sha256((HERE.parent / "verify.gp").read_bytes()).hexdigest()
    require(receipt["official_sha256"] == INPUT_DIGEST and receipt["class_program_sha256"] == gp_hash,
            "Input or class program differs")
    require(receipt["prior_certified_through"] == BASE and receipt["requested_end"] == REQUEST,
            "Unexpected original interval")
    prior = json.loads((HERE.parent / "rank256-window-25m.json").read_text())
    require(prior["new_interval_end_inclusive"] == BASE and prior["cofactor_norm_lower"] == BASE+1
            and prior["squared_minimum_lower"] == ceil_root(prime*(BASE+1), 128),
            "Prior certificate differs")
    end = BASE
    phases = []
    expected = []
    for part in receipt["phases"]:
        require(end == part["start_exclusive"], "Nonadjacent scan phases")
        lines = part["transcript"].splitlines()
        require(hashlib.sha256(part["transcript"].encode()).hexdigest() == part["transcript_sha256"],
                "Archived transcript digest mismatch")
        phase = audit_phase(lines, end, REQUEST, part["done"])
        expected.extend(line for line in lines if line.startswith(("JOIN ", "ROW ", "ROOT ")))
        end = phase["excluded_through"]
        phases.append(phase)
        if phase["first_unexcluded"] or part["done"]:
            require(len(phases) == len(receipt["phases"]), "Phase after completion or survivor")
    require(end > BASE and end == receipt["excluded_through"], "Unsupported endpoint")
    floor = ceil_root(prime*(end+1), 128)
    require(floor == receipt["squared_minimum_lower"], "Wrong original lower bound")
    if recompute:
        # Even an interrupted original phase can be replayed to its last complete row.
        lines, _, _ = class_scan(prime, root, phases[-1]["tested_through"], after=BASE, timeout=timeout)
        record = audit_phase(lines, BASE, phases[-1]["tested_through"], True)
        actual = [line for line in lines if line.startswith(("JOIN ", "ROW ", "ROOT "))]
        require(record["excluded_through"] == end and actual == expected, "Fresh class labels differ")
    return {"prior_certified_through": BASE, "excluded_through": end, "cofactor_norm_lower": end+1,
            "squared_minimum_lower": floor, "checked_rows": sum(s["checked_rows"] for s in phases),
            "joins": [j for s in phases for j in s["joins"]],
            "first_unexcluded": phases[-1]["first_unexcluded"], "recomputed_in_pari": recompute}


def main():
    if not __debug__:
        raise RuntimeError("Python assertions are required by the public input checker")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("--recompute", action="store_true", help="recompute every ideal-class label in PARI/GP")
    parser.add_argument("--timeout", type=int, default=7200, help="wall seconds for the optional fresh PARI run")
    args = parser.parse_args()
    with gzip.open(HERE / "class-window-results.json.gz", "rt") as f:
        receipt = json.load(f)
    print(json.dumps(verified(args.instance, receipt, args.recompute, args.timeout), indent=2))


if __name__ == "__main__":
    main()
