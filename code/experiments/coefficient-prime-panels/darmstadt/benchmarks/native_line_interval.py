"""Independent child-line ball count using bounded_form.c and bounded_tree.cpp.

Usage: native_line_interval.py {512,1024} /path/to/bounded-form /path/to/bounded-tree.
The native-line-shells.json receipt authenticates the word and the signed output.
"""
import argparse
import hashlib
import json
import subprocess
import time
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent


def run(n, form, tree):
    begin = time.monotonic()
    raw = (HERE / f"native-word-{n}.json").read_bytes()
    reference = json.loads((HERE / "native-line-shells.json").read_text())
    ref, = [entry for entry in reference["runs"] if entry["rank"] == n]
    assert hashlib.sha256(raw).hexdigest() == ref["word_sha256"]
    p = tuple(json.loads(raw)["best_word"])
    assert len(p) == n
    d, s = 128, n//128
    cap = sum(x*x for x in p)
    rows = []
    shift = p
    for _ in range(d):
        rows.append(shift)
        shift = tuple(-v for v in shift[-s:]) + shift[:-s]
    assert shift == tuple(-v for v in p)
    A = fmpz_mat(rows)
    gram = (A*A.transpose()).tolist()
    scale = (cap + (1<<26) - 1)//(1<<26)
    lower = [[int(x)//scale - d*int(i==j) for j,x in enumerate(row)]
             for i,row in enumerate(gram)]
    error = [[int(x)-scale*h for x,h in zip(row,small)]
             for row,small in zip(gram,lower)]
    assert all(row[i] > sum(abs(v) for j,v in enumerate(row) if i!=j)
               for i,row in enumerate(error))
    data = str(d)+"\n"+"\n".join(" ".join(map(str,row)) for row in lower)+"\n"
    descriptor = subprocess.run([form],input=data,text=True,capture_output=True,check=True,timeout=45)
    request = f"{d} {cap//scale} 45\n"+descriptor.stdout
    traversal = subprocess.run([tree],input=request,text=True,capture_output=True,check=True,timeout=60)
    status,nodes,leaf_count,_ = traversal.stderr.splitlines()[0].split()
    assert status == "complete"
    leaves = [list(map(int,line.split())) for line in traversal.stdout.splitlines()]
    assert len(leaves) == int(leaf_count) and all(len(row)==d for row in leaves)
    signed = set()
    grades = []
    for row in (fmpz_mat(leaves)*A).tolist():
        word = tuple(map(int,row))
        q = sum(x*x for x in word)
        if 0 < q <= cap:
            grades.append(q)
            signed.add(word)
            signed.add(tuple(-x for x in word))
    assert signed == set(rows) | {tuple(-x for x in row) for row in rows}
    digest = hashlib.sha256(json.dumps(sorted(signed),separators=(",",":")).encode()).hexdigest()
    assert min(grades) == ref["exact_squared_minimum"]
    assert digest == ref["physical_shell_sha256"] and len(signed) == 256
    return dict(rank=n,cap=cap,status=status,nodes=int(nodes),relaxed_leaves=len(leaves),
                minimum=min(grades),signed_count=len(signed),physical_sha256=digest,
                elapsed_seconds=time.monotonic()-begin)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rank",type=int,choices=[512,1024])
    parser.add_argument("form",type=Path)
    parser.add_argument("tree",type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.rank,args.form.resolve(),args.tree.resolve()),indent=2))
