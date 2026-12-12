"""Keep the pilot selector fixed. Run freeze, select, then compare."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "affine-orbit-pilot"
SOURCE = PILOT / "run.py"
SOURCE_HASH = "6413cd6561a871d8101385ec836daed2548311fd2a0fe4db8a6cb165a7296fdb"
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_HASH
spec = importlib.util.spec_from_file_location("frozen_orbit_selector", SOURCE)
p = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)


def cases():
    panel = [c for c in p.read(p.INPUT) if c["id"] not in p.IDS]
    assert len(panel) == len({c["id"] for c in panel}) == 27
    return panel


def manifest():
    assert p.pinned() == p.read(PILOT / "frozen.json")
    return {"pilot_sha256": SOURCE_HASH, "pilot_freeze": p.digest((PILOT/"frozen.json").read_bytes()),
            "wrapper_sha256": p.digest(Path(__file__).read_bytes()),
            "protocol_sha256": p.digest((HERE/"protocol.md").read_bytes()),
            "original_inputs_sha256": p.digest(p.INPUT.read_bytes()),
            "public_case_sha256": {c["id"]: p.digest(json.dumps(
                {k: c[k] for k in ("id", "G", "J")}, separators=(",", ":")).encode())
                for c in cases()}}


def cpu_seconds():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def worker(name):
    case = next(c for c in cases() if c["id"] == name)
    g, j = (fmpz_mat(case[k]) for k in ("G", "J"))
    d = g.nrows()
    assert g == g.transpose() and j.transpose()*g*j == g
    n = next((a for a in range(1, d+1) if j**a == -(j**0)), None)
    assert n and n & (n-1) == 0 and d % n == 0
    if n != d:
        result = {"id": name, "status": "unsupported_rank",
                  "reason": "a single scalar orbit has rank at most the field degree",
                  "dimension": d, "corrected_attempts": 0}
    else:
        assert d == 32   # Every full-rank case in this fixed panel.
        result = {"status": "complete", **p.select_case(name)}
    result.update(field_degree=n, ring_rank=d//n, cpu_seconds=round(cpu_seconds(), 4))
    print(json.dumps(result))


def timed(name):
    start = time.monotonic()
    try:
        proc = subprocess.run([sys.executable, "-B", __file__, "worker", name],
                              text=True, capture_output=True, timeout=60)
        if proc.returncode:
            result = {"id": name, "status": "failed", "error": proc.stderr[-2000:]}
        else:
            result = json.loads(proc.stdout)
    except subprocess.TimeoutExpired:
        result = {"id": name, "status": "timeout"}
    result["wall_seconds"] = round(time.monotonic()-start, 4)
    p.write_once(HERE / "cases" / (name+".json"), result)
    print(name, result["status"], result["wall_seconds"], flush=True)
    return result


def select():
    assert p.read(HERE/"frozen.json") == manifest()
    (HERE/"cases").mkdir()
    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=2) as pool:
        result = list(pool.map(timed, (c["id"] for c in cases())))
    p.write_once(HERE/"results.json", {"wall_seconds": round(time.monotonic()-start, 4),
                                       "cases": result})


def raw_menu(g):
    u = p.gram_lll(g)
    columns = [p.column(u, i) for i in range(u.ncols())]
    targets = columns.copy()
    labels = [f"b{i+1}" for i in range(len(columns))]
    for i in range(len(columns)):
        for j in range(i+1, len(columns)):
            for sign in (1,-1):
                targets.append(tuple(a + sign*b for a,b in zip(columns[i],columns[j])))
                labels.append(f"b{i+1}{'+' if sign==1 else '-'}b{j+1}")
    return columns, p.from_columns(targets), labels


def coset_test(g, act, result, shell):
    start = time.monotonic()
    cpu = cpu_seconds()
    columns, targets, labels = raw_menu(g)
    assert p.energies(g, targets).count(result["raw"]["minimum"]) == result["raw"]["tied_proposals"]
    minima = p.from_columns(shell)
    details = []
    for a in result["anchors"]:
        i = a["source_column"]-1
        c = p.from_columns(p.orbit(columns[i], act))
        assert abs(int(c.det())) == a["orbit_index"]
        numer, den = c.inv().numer_denom()
        assert den > 0 and numer*c == den*(c**0)
        def classes(v):
            residues = (numer*v).transpose().tolist()
            return [tuple(int(x % den) for x in r) for r in residues]
        target_key = classes(targets)
        truth_key = classes(minima)
        groups = defaultdict(list)
        for j,key in enumerate(target_key):
            groups[key].append(j)
        counts = Counter(truth_key)
        common = set(groups).intersection(counts)
        zero = (0,)*g.nrows()
        matched = sum(len(groups[key])*counts[key] for key in common)
        row = {"anchor": i+1, "orbit_index": a["orbit_index"], "pairs_tested": len(shell)*len(labels),
               "target_cosets": len(groups), "minimum_cosets": len(counts),
               "shared_cosets": len(common), "matched_pairs": matched,
               "matching_zero_coset_pairs": len(groups.get(zero,()))*counts.get(zero,0),
               "matching_targets": sum(len(groups[key]) for key in common),
               "reachable_shell_words": sum(counts[key] for key in common)}
        if common:
            k = min(common, key=lambda x: (x==zero,x))
            s, t = groups[k][0], truth_key.index(k)
            dif = p.from_columns([tuple(x-y for x,y in zip(p.column(targets,s),shell[t]))])
            coeff = c.inv()*dif
            z, denominator = coeff.numer_denom()
            assert denominator == 1 and c*z == dif
            row["example"] = {"target": labels[s], "minimum": shell[t], "zero_coset": k==zero,
                              "quotient": p.column(z,0)}
        details.append(row)
    matches = sum(a["matched_pairs"] for a in details)
    zeroes = sum(a["matching_zero_coset_pairs"] for a in details)
    return {"id": result["id"], "raw_targets":len(labels), "complete_shell_size":len(shell),
            "pairs_tested":sum(a["pairs_tested"] for a in details),
            "matches":matches,"nonzero_coset_matches":matches-zeroes,
            "classification": ("nearest-plane miss" if matches>zeroes else
                               "only zero coset reachable" if matches else "no reachable coset"),
            "anchors":details, "wall_seconds":round(time.monotonic()-start,4),
            "cpu_seconds":round(cpu_seconds()-cpu,4)}


def compare():
    results = p.read(HERE/"results.json")["cases"]
    public = cases()
    assert [r["id"] for r in results] == [c["id"] for c in public]
    assert p.read(HERE/"frozen.json") == manifest()
    ref_path = p.EXP/"ramified_pullback_truth.json"
    ref = {c["id"]: c for c in p.read(ref_path)["cases"]}
    comparisons, audits = [], []
    for res,c in zip(results,public):
        validation_start = time.monotonic()
        name=c["id"]
        truth=ref[name]
        g,act=(fmpz_mat(c[k]) for k in ("G","J"))
        shell=sorted(set(map(tuple,truth["minima"])))
        m=truth["minimum"]
        assert len(shell)==len(truth["minima"]) and set(p.energies(g,p.from_columns(shell)))=={m}
        row={"id":name,"status":res["status"],"reference_minimum":m,"shell_size":len(shell)}
        if res["status"]=="complete":
            for a in res["anchors"]:
                if a["minimum"] is not None:
                    word=tuple(a["witness"])
                    assert p.energies(g,p.from_columns([word]))==[a["minimum"]]
                    assert (word in shell)==(a["minimum"]==m)
            for flag in ("columns","pairs","raw","corrected","selected"):
                obj=res[flag]
                row[flag]=obj["minimum"] if obj else None
                if obj:
                    x=tuple(obj["witness"])
                    assert p.energies(g,p.from_columns([x]))==[obj["minimum"]]
                    assert (x in shell)==(obj["minimum"]==m)
            row["hit"]=row["selected"]==m
            if not row["hit"]:
                start=time.monotonic()
                remaining=max(.001,60-res["wall_seconds"]-(start-validation_start))
                try:
                    proc=subprocess.run([sys.executable,"-B",__file__,"diagnose",name],
                                        text=True,capture_output=True,timeout=remaining)
                    audit=(json.loads(proc.stdout) if proc.returncode==0 else
                           {"id":name,"classification":"diagnostic failure","error":proc.stderr[-2000:]})
                except subprocess.TimeoutExpired:
                    audit={"id":name,"classification":"diagnostic timeout"}
                audit["subprocess_wall_seconds"]=round(time.monotonic()-start,4)
                audits.append(audit)
                row["miss_reason"]=audits[-1]["classification"]
        row["posthoc_wall_seconds"]=round(time.monotonic()-validation_start,4)
        comparisons.append(row)
    p.write_once(HERE/"comparison.json", {"reference_sha256":p.digest(ref_path.read_bytes()),
                                         "cases":comparisons,"miss_audits":audits})
    for row in comparisons:
        print(row["id"],row["status"],row.get("raw"),row.get("selected"),
              row["reference_minimum"],row.get("miss_reason",""))


if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="freeze":
        p.write_once(HERE/"frozen.json",manifest())
    elif mode=="select":
        select()
    elif mode=="compare":
        compare()
    elif mode=="worker":
        worker(sys.argv[2])
    elif mode=="diagnose":
        name=sys.argv[2]
        c=next(x for x in cases() if x["id"]==name)
        r=p.read(HERE/"cases"/(name+".json"))
        truth=next(x for x in p.read(p.EXP/"ramified_pullback_truth.json")["cases"] if x["id"]==name)
        print(json.dumps(coset_test(fmpz_mat(c["G"]),fmpz_mat(c["J"]),r,
                                    sorted(set(map(tuple,truth["minima"]))))))
    else:
        raise ValueError(mode)
