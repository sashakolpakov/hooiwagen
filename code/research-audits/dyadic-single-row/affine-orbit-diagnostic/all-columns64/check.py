"""One retrospective check of every column orbit on the frozen degree-64 input."""

from collections import defaultdict
import importlib.util
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

from flint import fmpz_mat


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
FIX = BASE / "no-descent-64"
SELECT = BASE / "affine-orbit-degree64"
EIGHT = HERE.parent / "degree64/results.json"
PILOT = BASE / "affine-orbit-pilot/run.py"
spec = importlib.util.spec_from_file_location("original_selector", PILOT)
p = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)
SOURCE = "6413cd6561a871d8101385ec836daed2548311fd2a0fe4db8a6cb165a7296fdb"
INPUT = "42f92222a56516740eb934b800595a7bfe55ee1aa7667d6944385397490461c6"


def manifest():
    files = [Path(__file__).resolve(), HERE/"PROTOCOL.md", PILOT, *p.DEPS,
             FIX/"input.json", FIX/"verification-only.json", SELECT/"progress.jsonl",
             SELECT/"public-receipt.json", EIGHT]
    assert p.digest(PILOT.read_bytes()) == SOURCE
    assert p.digest((FIX/"input.json").read_bytes()) == INPUT
    return {"wall_cap_seconds":120, "files":{str(f.relative_to(p.ROOT)):p.digest(f.read_bytes())
                                            for f in files}}


def full_matches(c, menu, words, t_ids, w_ids):
    num, d = c.inv().numer_denom()
    assert num*c == d*(c**0)
    def classes(vectors, ids):
        rows = (num*p.from_columns([vectors[i] for i in ids])).transpose().tolist()
        grouped = defaultdict(list)
        for i,row in zip(ids,rows):
            grouped[tuple(int(x % d) for x in row)].append(i)
        return grouped
    raw, shell = classes(menu,t_ids), classes(words,w_ids)
    common = sorted(raw.keys() & shell.keys())
    hits = []
    for key in common:
        i,j = raw[key][0],shell[key][0]
        diff = p.from_columns([tuple(a-b for a,b in zip(menu[i],words[j]))])
        v = num*diff
        assert all(x % d == 0 for x in v.entries()) and c*v == d*diff
        hits.append({"target_ids":raw[key],"minimum_ids":shell[key],
                     "zero_coset":not any(key),
                     "example_integral_quotient":[int(x//d) for x in v.entries()]})
    return hits


def worker():
    start = time.monotonic()
    public = p.read(FIX/"input.json")
    g,j = (fmpz_mat(public[k]) for k in ("G","J"))
    n=g.nrows()
    assert n==64 and j**n==-(j**0) and j.transpose()*g*j==g and g==g.transpose()
    u=p.gram_lll(g)
    columns=[p.column(u,i) for i in range(n)]
    menu=columns.copy()
    for i in range(n):
        for k in range(i+1,n):
            for sign in (1,-1):
                menu.append(tuple(a+sign*b for a,b in zip(columns[i],columns[k])))
    assert len(menu)==4096
    past=[json.loads(s) for s in (SELECT/"progress.jsonl").read_text().splitlines()]
    energies=p.energies(g,p.from_columns(menu))
    assert energies==next(z["values"] for z in past if z["stage"]=="raw_energies")
    menu.append((0,)*n)
    raw=p.from_columns(menu)
    original={z["source_column"]:z for z in p.read(EIGHT)["anchors"]}
    assert len(original)==8
    words=[tuple(v) for v in p.read(FIX/"verification-only.json")["signed_minima_original_written_coordinates"]]
    shell=p.from_columns(words)
    assert len(words)==len(set(words))==256 and p.energies(g,shell)==[4]*256
    assert {tuple(int(a) for a in v) for v in (j*shell).transpose().tolist()}==set(words)
    e=p.from_columns([(1,)+(0,)*(n-1)])
    results=[]
    with (HERE/"progress.jsonl").open("x",buffering=1) as log:
        for col,y in enumerate(columns,1):
            c=p.from_columns(p.orbit(y,j))
            index=abs(int(c.det()))
            assert index>0
            if col in original:
                assert original[col]["orbit_index"]==index and original[col]["anchor_energy"]==energies[col-1]
            row,den=c.transpose().solve(e).transpose().numer_denom()
            assert den>0 and row*c == den*e.transpose()
            tkeys=[int(a%den) for a in (row*raw).entries()]
            wkeys=[int(a%den) for a in (row*shell).entries()]
            shared=set(tkeys)&set(wkeys)
            t_ids=[i for i,v in enumerate(tkeys) if v in shared]
            w_ids=[i for i,v in enumerate(wkeys) if v in shared]
            matches=full_matches(c,menu,words,t_ids,w_ids) if shared else []
            matched=sum(len(a["target_ids"])*len(a["minimum_ids"]) for a in matches)
            zero_pairs=sum(len(a["minimum_ids"]) for a in matches if 4096 in a["target_ids"])
            if col in original:
                assert matched-zero_pairs==original[col]["common_pairs"]
                assert zero_pairs==original[col]["zero_minima"]
            record={"source_column":col,"previous_eight":col in original,
                    "energy":energies[col-1],"orbit_index":index,
                    "row_numerator":p.column(row.transpose(),0),"row_denominator":int(den),
                    "first_row_target_classes_with_zero":len(set(tkeys)),
                    "first_row_minimum_classes":len(set(wkeys)),"first_row_common":len(shared),
                    "possible_targets_after_first_row":len(t_ids),
                    "possible_minima_after_first_row":len(w_ids),
                    "possible_zero_targets_after_first_row":int(0 in shared),
                    "raw_target_minimum_pairs":matched-zero_pairs,
                    "zero_target_minimum_pairs":zero_pairs,"exact_matches":matches}
            results.append(record)
            log.write(json.dumps(record,separators=(",",":"))+"\n")
    cpu=resource.getrusage(resource.RUSAGE_SELF)
    return {"status":"complete","public_id":public["id"],"ambient_gram_lll_columns":columns,
            "energy":4,"minima":len(words),"raw_targets":4096,"extra_zero_targets":1,
            "anchors":results,"implicit_raw_pairs":n*4096*len(words),
            "implicit_zero_pairs":n*len(words),
            "raw_matches":sum(r["raw_target_minimum_pairs"] for r in results),
            "zero_matches":sum(r["zero_target_minimum_pairs"] for r in results),
            "full_residue_anchors":sum(bool(r["first_row_common"]) for r in results),
            "worker_cpu_seconds":round(cpu.ru_utime+cpu.ru_stime,5),
            "worker_inner_wall_seconds":round(time.monotonic()-start,5)}


def run():
    assert manifest()==p.read(HERE/"frozen.json")
    assert not (HERE/"results.json").exists() and not (HERE/"progress.jsonl").exists()
    start=time.monotonic()
    try:
        child=subprocess.run([sys.executable,"-B",__file__,"worker"],capture_output=True,
                             text=True,timeout=120)
        result=(json.loads(child.stdout) if child.returncode==0 else
                {"status":"failed","returncode":child.returncode,"error":child.stderr[-3000:]})
    except subprocess.TimeoutExpired:
        result={"status":"timeout","cap_seconds":120}
    path=HERE/"progress.jsonl"
    result["completed_anchors"]=len(path.read_text().splitlines()) if path.exists() else 0
    result["wall_seconds"]=round(time.monotonic()-start,5)
    p.write_once(HERE/"results.json",result)
    print(result["status"],result["completed_anchors"],result.get("raw_matches"),
          result.get("zero_matches"),result["wall_seconds"])


if __name__=="__main__":
    if sys.argv[1:]==["freeze"]:
        p.write_once(HERE/"frozen.json",manifest())
    elif sys.argv[1:]==["run"]:
        run()
    elif sys.argv[1:]==["worker"]:
        print(json.dumps(worker()))
    else:
        raise SystemExit("usage: check.py freeze|run")
