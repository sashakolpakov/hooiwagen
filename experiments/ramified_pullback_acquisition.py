"""Freeze and test exact acquisition on ramified pullback lines.

Run this script with freeze once, then with run --jobs 4. Pass --output-dir DIR
to replay into an empty directory. Selection receives only id, G and J.
"""
import argparse
import ast
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import platform
import signal
import subprocess
from time import monotonic

from flint import fmpz_mat
from deterministic_gram_lll import lll_basis
from exact_svp import NodeLimit, enumerate_minimum
from lower_field_acquisition import eye, field_degree, int_rows, rational_span, saturated_basis, vector

HERE = Path(__file__).resolve().parent
PREFIX = "ramified_pullback_"
TAG = "ramified-pullback-acquisition-v1-2026-12-05"
PROTOCOL = {
    "tag": TAG, "fresh_seeds": list(range(8)), "nodes_per_child": 100_000,
    "nodes_per_case": 2_000_000, "lll_wall_seconds_per_case": 180,
    "reference_nodes_per_case": 5_000_000, "reference_wall_seconds_per_case": 150,
    "order": "All ramified levels ascending, every exact LLL column in column order, physical then pullback. Solve unique rational quartic spans in first-encounter order.",
    "baseline": "All unrotated level-zero Gram-LLL columns, with both signs; separately record best raw flag column and that single chosen quartic line.",
    "metric": "All child costs use the original G; saturate rational field lines in the original integer lattice.",
    "budget": "Parent and child exact LLL wall time share one per-case budget. Exact enumeration charges all visited nodes, or the entire available allowance on a node cap. Retain all cases and incomplete work.",
    "reference": "After all selectors finish, load two historic references. Independently run ambient PARI proposal and exact rational LDL shell certification on eight fresh cases and two controls. Compare both delayed controls to the independently classified interval shells.",
    "membership": "Normalize every nonzero shell vector's quartic orbit by its first independent coordinate rows. Compare full normalized rational matrices with every selected line and cross-check its exact child energy.",
    "attempt_fields": ["level", "column", "branch (0 physical, 1 pullback)", "original_column_energy", "line_id"],
}


def load(path):
    return json.loads(path.read_text())


def save(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    scratch = path.with_suffix(path.suffix + ".tmp")
    scratch.write_text(json.dumps(obj, separators=(",", ":")) + "\n")
    scratch.replace(path)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def fresh_inputs():
    from sympy import Matrix, eye as sym_eye
    from acquisition_corpus import _integer_rows, _negacyclic
    raw = load(HERE / "nonfree_input.json")
    b, den = Matrix(raw["coefficient_basis_numerator"]), raw["basis_denominator"]
    n = b.rows
    scalar = _negacyclic([0, 1] + [0] * (n-2))
    action = _integer_rows(b.inv() * scalar * b)
    rows = []
    for seed in PROTOCOL["fresh_seeds"]:
        weight = sym_eye(n)
        for stream in range(2):
            coeff = [sha256(f"{TAG}|{seed}|{stream}|{i}".encode("ascii")).digest()[0] % 3 - 1 for i in range(n)]
            f = _negacyclic(coeff)
            weight += f.T * f
        rows.append({"id": f"pullback-nonfree-{seed}", "G": _integer_rows(b.T * weight * b / den**2), "J": action})
    return rows


def freeze():
    from ramified_pullback_controls import controls
    names = [HERE / (PREFIX + x + ".json") for x in ("manifest", "protocol", "inputs")]
    if any(p.exists() for p in names):
        raise FileExistsError("A frozen study already exists")
    groups = {
        "original": load(HERE / "acquisition_inputs.json"),
        "prior_holdout": load(HERE / "ramified_flag_holdout_inputs.json"),
        "delayed_controls": controls(), "fresh": fresh_inputs(),
    }
    inputs = [{k:c[k] for k in ("id","G","J")} for group in groups.values() for c in group]
    if len(inputs) != 28 or len({c["id"] for c in inputs}) != len(inputs):
        raise ValueError("Expected 28 distinct public inputs")
    save(names[1], PROTOCOL)
    save(names[2], inputs)
    paths = set(names[1:])
    paths.update(HERE / name for name in ("acquisition_inputs.json", "ramified_flag_holdout_inputs.json",
        "nonfree_input.json","acquisition_truth.json","ramified_flag_holdout_truth.json"))
    pending = [Path(__file__).resolve()]
    while pending:
        path = pending.pop()
        if path in paths:
            continue
        paths.add(path)
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.ImportFrom) and node.module:
                dependency = HERE / (node.module + ".py")
                if dependency.is_file():
                    pending.append(dependency)
    import flint
    manifest = {"cohorts": {k:[c["id"] for c in g] for k,g in groups.items()},
                "python":platform.python_version(), "python_flint":flint.__version__,
                "source_sha256":{p.name:digest(p) for p in sorted(paths)}}
    save(names[0], manifest)
    print("Frozen manifest SHA-256", digest(names[0]), flush=True)


def verify():
    path = HERE / (PREFIX + "manifest.json")
    manifest = load(path)
    for name, expected in manifest["source_sha256"].items():
        if digest(HERE / name) != expected:
            raise ValueError("Frozen dependency changed: " + name)
    if load(HERE / (PREFIX + "protocol.json")) != PROTOCOL:
        raise ValueError("Protocol mismatch")
    return manifest, digest(path)


def columns(matrix):
    return [[int(a) for a in row] for row in matrix.transpose().tolist()]


def orbit_columns(word, powers):
    return fmpz_mat([vector(a * word) for a in powers]).transpose()


class LLLTimeout(Exception):
    pass


def interrupt_lll(signum, frame):
    raise LLLTimeout()


def select(case):
    started = monotonic()
    g, j = fmpz_mat(case["G"]), fmpz_mat(case["J"])
    d, n = g.nrows(), field_degree(j)
    if n < 4 or d % n or j.transpose() * g * j != g or g.transpose() != g:
        raise ValueError("Incompatible dyadic input")
    ident = eye(d)
    p = ident - j
    generator = j ** (n // 4)
    powers = [ident, generator, generator**2, generator**3]
    lll_seconds = 0.0
    calls = Counter()

    def reduce(gram, kind):
        nonlocal lll_seconds
        available = PROTOCOL["lll_wall_seconds_per_case"] - lll_seconds
        if available <= 0:
            raise LLLTimeout()
        calls[kind] += 1
        before = monotonic()
        signal.setitimer(signal.ITIMER_REAL, available)
        try:
            return fmpz_mat(lll_basis(int_rows(gram)))
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            lll_seconds += monotonic() - before

    signal.signal(signal.SIGALRM, interrupt_lll)
    h = power = ident
    levels, attempts, lines, signatures, spaces = [], [], [], {}, []
    for level in range(n):
        if abs(h.det()) != 2 ** (level * (d // n)):
            raise ArithmeticError("Ramified index")
        try:
            u = reduce(h.transpose() * g * h, "ambient")
        except LLLTimeout:
            levels.append({"level":level,"status":"lll_time_budget"})
        else:
            physical = h * u
            pulled, den = (power.inv() * physical).numer_denom()
            if den != 1 or power * pulled != physical or abs(pulled.det()) != 1:
                raise ArithmeticError("Pullback did not give a full integral basis")
            levels.append({"level":level,"status":"complete","pullback_columns":columns(pulled)})
            bases = [physical, pulled]
            energies = [x.transpose() * g * x for x in bases]
            phase = [[columns(a * x) for a in powers] for x in bases]
            for k in range(d):
                for branch in (0, 1):
                    rows = [phase[branch][t][k] for t in range(4)]
                    sig = rational_span(rows)
                    if sig[0] != 4:
                        raise ArithmeticError("Wrong rational line degree")
                    idx = signatures.get(sig)
                    if idx is None:
                        idx = len(lines)
                        signatures[sig] = idx
                        spaces.append(sig)
                        lines.append({"generator":rows[0],"first":[level,k,branch]})
                    attempts.append([level,k,branch,int(energies[branch][k,k]),idx])
        h = (p * h).transpose().hnf().transpose()
        power = p * power
    if h != 2 * ident:
        raise ArithmeticError("Incorrect terminal ramified lattice")

    paid = 0
    for line, sig in zip(lines, spaces):
        allowance = min(PROTOCOL["nodes_per_child"], PROTOCOL["nodes_per_case"] - paid)
        if allowance <= 0:
            line.update(status="case_node_budget",nodes=0)
            continue
        basis = saturated_basis(sig, d)
        child = basis.transpose() * g * basis
        try:
            u = reduce(child, "child")
        except LLLTimeout:
            line.update(status="lll_time_budget",nodes=0)
            continue
        basis = basis * u
        child = u.transpose() * child * u
        upper = min(int(child[i,i]) for i in range(4))
        try:
            energy, coords, nodes = enumerate_minimum(int_rows(child), upper, allowance)
        except NodeLimit:
            line.update(status="child_node_budget",nodes=allowance,upper=upper)
            paid += allowance
            continue
        w = basis * fmpz_mat(4, 1, min(coords))
        if int((w.transpose()*g*w)[0,0]) != energy:
            raise ArithmeticError("Invalid lifted child witness")
        line.update(status="complete",nodes=nodes,energy=energy,witness=vector(w),ties=len(coords),upper=upper)
        paid += nodes
    return {"id":case["id"],"dimension":d,"field_degree":n,"ring_rank":d//n,
            "levels":levels,"attempts":attempts,"lines":lines,"nodes":paid,
            "lll_calls":dict(calls),"lll_seconds":lll_seconds,"elapsed_seconds":monotonic()-started}


def reference(case):
    from acquisition_corpus import solve_truth, shell_diagnostics
    before = monotonic()
    try:
        r = solve_truth({"gram":case["G"]}, PROTOCOL["reference_nodes_per_case"],
                        PROTOCOL["reference_wall_seconds_per_case"])
        if case["id"].startswith("pullback-nonfree-"):
            fixture = load(HERE / "nonfree_input.json")
            r.update(shell_diagnostics({"physical_basis_numerator":fixture["coefficient_basis_numerator"],
                                        "physical_basis_denominator":fixture["basis_denominator"]},r["minima"]))
        return {"id":case["id"],**r}
    except (RuntimeError, subprocess.TimeoutExpired) as error:
        return {"id":case["id"],"censored":str(error),"elapsed_seconds":monotonic()-before}


def independent_line(word,powers):
    d = len(word)
    basis = orbit_columns(fmpz_mat(d,1,word),powers)
    rref, _, rank = basis.transpose().rref()
    if rank != 4:
        raise ArithmeticError("Reference line dimension")
    pivots = [next(k for k in range(d) if rref[i,k]) for i in range(4)]
    square = fmpz_mat([[basis[i,k] for k in range(4)] for i in pivots])
    normalized, den = (basis * square.inv()).numer_denom()
    return int(den), tuple(int(x) for x in normalized.entries())


def evaluate(case,record,truth):
    if "censored" in truth or "error" in record:
        return {"id":case["id"],"reference_status":truth.get("censored","complete"),"selector_error":record.get("error")}
    g,j = fmpz_mat(case["G"]), fmpz_mat(case["J"])
    d, n = g.nrows(), field_degree(j)
    a, ident = j ** (n//4), eye(d)
    powers = [ident,a,a**2,a**3]
    shell = {tuple(w) for w in truth["minima"]}
    mu = truth["minimum"]
    shell_lines = defaultdict(set)
    for w in shell:
        x = fmpz_mat(d,1,w)
        if (x.transpose()*g*x)[0,0] != mu:
            raise ArithmeticError("Invalid ambient reference word")
        shell_lines[independent_line(w,powers)].add(w)
    keys = [independent_line(line["generator"],powers) for line in record["lines"]]
    if len(set(keys)) != len(keys):
        raise ArithmeticError("Duplicate rational line in selector output")
    for idx,line in enumerate(record["lines"]):
        if line["status"] == "complete":
            witness = fmpz_mat(d,1,line["witness"])
            if (witness.transpose()*g*witness)[0,0] != line["energy"] or independent_line(line["witness"],powers)!=keys[idx]:
                raise ArithmeticError("Invalid reported child witness")
            if bool(shell_lines.get(keys[idx])) != (line["energy"]==mu):
                raise ArithmeticError("Exact membership disagrees with child enumeration")
    attempts=record["attempts"]
    best_raw=min((x for x in attempts if x[2]==0),key=lambda x:(x[3],x[0],x[1]),default=None)
    selections={"old_selected_line":[best_raw] if best_raw else [],
                "physical_lines":[x for x in attempts if x[2]==0],
                "pullback_lines":[x for x in attempts if x[2]==1],"union":attempts}
    result={"id":case["id"],"minimum":mu,"shell_size":len(shell),"reference_nodes":truth.get("enumeration_nodes"),
            "successful_levels":sum(v["status"]=="complete" for v in record["levels"]),
            "line_statuses":dict(Counter(x["status"] for x in record["lines"])),"branches":{}}
    for name,group in selections.items():
        indices={x[4] for x in group}
        hits=set().union(*(shell_lines.get(keys[i],set()) for i in indices))
        solved=[x for x in group if record["lines"][x[4]]["status"]=="complete"]
        best=min(solved,key=lambda x:(record["lines"][x[4]]["energy"],*x[:3]),default=None)
        result["branches"][name]={"attempts":len(group),"distinct":len(indices),"membership_count":len(hits),
             "hit_lines":[i for i in sorted(indices) if keys[i] in shell_lines],
             "energy":record["lines"][best[4]]["energy"] if best else None,"first_best":best,
             "solved":len({x[4] for x in solved})}
    attained=set()
    zero=[v for v in attempts if v[0]==0 and v[2]==0]
    for x in zero:
        v=tuple(record["levels"][0]["pullback_columns"][x[1]])
        attained.update({v,tuple(-a for a in v)} & shell)
    result["ordinary_lll"]={"energy":min((v[3] for v in zero),default=None),"shell_words":len(attained)}
    result["old_raw_flag"]=best_raw
    return result


def run(jobs,out):
    from ramified_pullback_controls import references
    manifest,fingerprint=verify()
    cases=load(HERE/(PREFIX+"inputs.json"))
    corpus={case["id"]:case for case in cases}
    ids=list(corpus)
    cohorts=manifest["cohorts"]
    if ids != [name for names in cohorts.values() for name in names]:
        raise ValueError("Frozen case order")
    def output(name):
        return out/(PREFIX+name+".json")
    if any(output(name).exists() for name in ("selector","truth","evaluation")):
        raise FileExistsError("Use an empty output directory for a new replay")
    selected,refs={},{}
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        pending={}
        # Interleave fresh reference jobs and selectors; each worker sees only
        # its own inputs and task. Neither evaluator nor selector shares state.
        for i,name in enumerate(ids):
            if i < len(cohorts["fresh"]+cohorts["delayed_controls"]):
                refname=(cohorts["fresh"]+cohorts["delayed_controls"])[i]
                pending[pool.submit(reference,corpus[refname])]=("truth",refname)
            pending[pool.submit(select,corpus[name])]=("selector",name)
        for future in as_completed(pending):
            kind,name=pending[future]
            try:
                row=future.result()
            except Exception as e:
                row={"id":name,("censored" if kind=="truth" else "error"):repr(e)}
            rows=selected if kind=="selector" else refs
            rows[name]=row
            save(output(kind),{"manifest_sha256":fingerprint,"cases":[rows[i] for i in ids if i in rows]})
            print(kind,name,"error" if "error" in row or "censored" in row else "done",flush=True)
    for name in ("acquisition_truth.json","ramified_flag_holdout_truth.json"):
        for row in load(HERE/name):
            refs[row["id"]]=row
    for analytic in references():
        row=refs[analytic["id"]]
        if "censored" in row:
            row.update(gp_censored=row.pop("censored"),**analytic)
        else:
            if row["minimum"]!=analytic["minimum"] or set(map(tuple,row["minima"]))!=set(analytic["minima"]):
                raise ArithmeticError("Delayed control references disagree")
            row.update({k:v for k,v in analytic.items() if k not in ("minima","minimum")})
    save(output("truth"),{"manifest_sha256":fingerprint,"cases":[refs[i] for i in ids]})
    evaluation=[evaluate(corpus[i],selected[i],refs[i]) for i in ids]
    save(output("evaluation"),{"manifest_sha256":fingerprint,"cohorts":cohorts,"cases":evaluation})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("freeze","run","verify"))
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--output-dir",type=Path,default=HERE)
    args=parser.parse_args()
    if args.mode=="freeze":
        freeze()
    elif args.mode=="verify":
        print(verify()[1])
    else:
        run(args.jobs,args.output_dir)
