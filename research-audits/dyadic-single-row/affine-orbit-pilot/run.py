"""Frozen nearest-plane selector. Run freeze, then select, then compare."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import time

import flint
from flint import fmpq_mat, fmpz_mat


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EXP = ROOT / "experiments"
ARCHIVE = ROOT / "research-audits/original-target-2026-12-05/hermitian-projection"
INPUT = ARCHIVE / "inputs.json"
IDS = ("fresh-nonfree-2", *(f"hermitian-nonfree-{j}" for j in range(12, 16)))
SECONDS = 60
DEPS = [EXP / name for name in (
    "deterministic_gram_lll.py", "exact_svp.py", "scalar_schur.py", "sunit_probe.py"
)]
sys.path.insert(0, str(EXP))
from deterministic_gram_lll import lll_basis
from exact_svp import ldl


def read(path):
    return json.loads(path.read_text())


def write_once(path, obj):
    with path.open("x") as file:
        json.dump(obj, file, indent=2)
        file.write("\n")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def pinned():
    cases = {c["id"]: c for c in read(INPUT)}
    return {
        "python": platform.python_version(), "python_flint": flint.__version__,
        "sha256": {str(p.relative_to(ROOT)): digest(p.read_bytes())
                   for p in [Path(__file__).resolve(), HERE / "protocol.md", INPUT, *DEPS]},
        "public_case_sha256": {key: digest(json.dumps(
            {k: cases[key][k] for k in ("id", "G", "J")},
            separators=(",", ":")).encode()) for key in IDS},
    }


def rows(a):
    return [list(map(int, r)) for r in a.tolist()]


def column(a, j):
    return tuple(int(a[i, j]) for i in range(a.nrows()))


def from_columns(cols):
    return fmpz_mat(cols).transpose()


def gram_lll(g):
    u = fmpz_mat(lll_basis(rows(g)))
    assert abs(u.det()) == 1
    return u


def orbit(y, act):
    v = from_columns([y])
    cols = []
    for _ in range(act.nrows()):
        cols.append(column(v, 0))
        v = act * v
    assert column(v, 0) == tuple(-a for a in y)
    return cols


def energies(g, x):
    gx = g * x
    return [int(sum(x[i, j] * gx[i, j] for i in range(x.nrows())))
            for j in range(x.ncols())]


def babai(g, b, targets):
    """For q=B'GB=L diag(d)L', round L'B^-1 x back to front."""
    h = b.transpose() * g * b
    lower, _ = ldl(rows(h))
    upper = fmpq_mat([[str(v) for v in row] for row in lower]).transpose()
    form = upper * b.inv()
    d = g.nrows()
    den, upper_int, form_int = [], [], []
    for i in range(d):
        a = [upper[i, j] for j in range(d)]
        w = [form[i, j] for j in range(d)]
        s = math.lcm(*(int(v.denominator) for v in a+w))
        den.append(s)
        upper_int.append([int(v*s) for v in a])
        form_int.append([int(v*s) for v in w])
    form_int = fmpz_mat(form_int)
    assert form_int * b == fmpz_mat(upper_int)
    numerators = rows(form_int * targets)
    corrections = [None] * d
    for j in reversed(range(d)):
        cur = numerators[j]
        for k in range(j+1, d):
            a = upper_int[j][k]
            if a:
                cur = [v-a*t for v, t in zip(cur, corrections[k])]
        s = den[j]
        corrections[j] = [(2*v+s)//(2*s) for v in cur]
    coeff = fmpz_mat(corrections)
    z = targets - b * coeff
    rem = rows(form_int * z)
    assert all(-den[i] <= 2*t < den[i] for i, row in enumerate(rem) for t in row)
    return z


def summary(values, points, labels):
    pos = [i for i, e in enumerate(values) if e > 0]
    assert all(e >= 0 for e in values)
    if not pos:
        return {"minimum": None, "nonzero": 0}
    i = min(pos, key=lambda j: (values[j], column(points, j), labels[j]))
    return {"minimum": values[i], "nonzero": len(pos),
            "tied_proposals": sum(e == values[i] for e in values),
            "witness": column(points, i), "proposal": labels[i]}


def select_case(name):
    case = next(c for c in read(INPUT) if c["id"] == name)
    g, j = (fmpz_mat(case[k]) for k in ("G", "J"))
    d = g.nrows()
    assert set(case) == {"id", "G", "J"} and d == 32
    assert g == g.transpose() and j.transpose()*g*j == g and j**d == -(j**0)
    u = gram_lll(g)
    source = [column(u, i) for i in range(d)]
    values = energies(g, u)
    anchors, seen = [], set()
    for i in sorted(range(d), key=lambda h: (values[h], source[h], h)):
        o = orbit(source[i], j)
        key = min(o+[tuple(-a for a in v) for v in o])
        if key in seen:
            continue
        seen.add(key)
        anchors.append((i, o))
        if len(anchors) == 8:
            break
    menu = source.copy()
    labels = [f"b{i+1}" for i in range(d)]
    for i in range(d):
        for k in range(i+1, d):
            for s in (1, -1):
                menu.append(tuple(a+s*b for a, b in zip(source[i], source[k])))
                labels.append(f"b{i+1}{'+' if s==1 else '-'}b{k+1}")
    targets = from_columns(menu)
    raw = energies(g, targets)
    data = {"id": name, "dimension": d, "targets_per_anchor": len(menu),
            "columns": summary(values, u, labels[:d]),
            "pairs": summary(raw[d:], from_columns(menu[d:]), labels[d:]),
            "raw": summary(raw, targets, labels), "anchors": []}
    for i, o in anchors:
        c = from_columns(o)
        det = abs(int(c.det()))
        assert det
        v = gram_lll(c.transpose()*g*c)
        b = c * v
        z = babai(g, b, targets)
        e = energies(g, z)
        result = summary(e, z, labels)
        result.update({"source_column": i+1, "anchor_energy": values[i],
                       "orbit_index": det, "zero": len(menu)-result["nonzero"],
                       "strictly_lower_than_own_target": sum(0<a<b for a,b in zip(e,raw))})
        data["anchors"].append(result)
    data["corrected"] = min((a for a in data["anchors"] if a["minimum"] is not None),
                            key=lambda a: (a["minimum"], a["witness"], a["source_column"]),
                            default=None)
    data["selected"] = min((a for a in (data["raw"], data["corrected"]) if a),
                           key=lambda a: (a["minimum"], a["witness"]))
    assert len(menu) == d*d
    data["corrected_attempts"] = len(anchors)*len(menu)
    return data


def run_all():
    freeze = read(HERE / "frozen.json")
    assert freeze == pinned()
    assert not (HERE / "results.json").exists()
    results = []
    for name in IDS:
        start = time.monotonic()
        try:
            proc = subprocess.run([sys.executable, __file__, "worker", name], text=True,
                                  capture_output=True, timeout=SECONDS)
            if proc.returncode:
                result = {"id": name, "status": "failed", "error": proc.stderr[-2000:]}
            else:
                result = {"status": "complete", **json.loads(proc.stdout)}
        except subprocess.TimeoutExpired:
            result = {"id": name, "status": "timeout"}
        result["wall_seconds"] = round(time.monotonic()-start, 4)
        results.append(result)
        print(name, result["status"], result["wall_seconds"], flush=True)
    write_once(HERE / "results.json", results)


def compare():
    results = read(HERE / "results.json")
    assert len(results) == len(IDS) and [r["id"] for r in results] == list(IDS)
    assert read(HERE / "frozen.json") == pinned()
    old = read(EXP / "ramified_pullback_truth.json")["cases"]
    truth = {c["id"]: c for c in old}
    for name in IDS[1:]:
        truth[name] = read(ARCHIVE / "truth" / (name+".json"))
    inputs = {c["id"]: c for c in read(INPUT)}
    output = []
    for res in results:
        key = res["id"]
        ref = truth[key]
        g = fmpz_mat(inputs[key]["G"])
        row = {"id": key, "status": res["status"], "reference_minimum": ref.get("minimum")}
        if res["status"] == "complete":
            for part in ("columns", "pairs", "raw", "corrected", "selected"):
                item = res[part]
                if item is None:
                    row[part] = None
                    continue
                assert energies(g, from_columns([item["witness"]])) == [item["minimum"]]
                row[part] = item["minimum"]
            row["hit"] = row["selected"] == row["reference_minimum"]
        output.append(row)
    write_once(HERE / "comparison.json", output)
    for x in output:
        print(x)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("freeze", "select", "compare", "worker"))
    parser.add_argument("case", nargs="?", choices=IDS)
    args = parser.parse_args()
    if args.mode == "freeze":
        write_once(HERE / "frozen.json", pinned())
    elif args.mode == "select":
        run_all()
    elif args.mode == "compare":
        compare()
    else:
        print(json.dumps(select_case(args.case)))
