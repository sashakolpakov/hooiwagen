"""Replay the exact Hooiwagen head search against stored suffix receipts."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
SUBMISSIONS = HERE.parents[3]
sys.path[:0] = [str(SUBMISSIONS), str(SUBMISSIONS.parent)]
from public_forms import lower_form, verify_small_search_range
from verification import Basis, digest

BLIND = HERE / "blind-cosets-result.json"
PILOT = HERE / "pilot-coset-20000000.json"
RERUN = HERE / "blind-cosets-guard-rerun.json"

def replay(worker, matrix, lower, original, band, suffix, expected):
    n = original.rank
    scale, weights, triangle = lower
    low, cap = band
    descriptor = [[n,scale,cap,expected["limit"],n-len(suffix)], suffix, weights,
                  *[row[i:] for i,row in enumerate(triangle)]]
    wire = "\n".join(" ".join(map(str,row)) for row in descriptor).encode()
    if digest(wire) != expected["desc"]:
        raise ValueError("Descriptor digest mismatch")
    run = subprocess.run([str(worker.resolve())], input=wire, capture_output=True, timeout=180)
    nodes, leaves, reason = run.stderr.decode().strip().split(maxsplit=2)
    counters = (int(nodes),int(leaves),reason)
    if counters != (expected["nodes"],expected["leaves"],expected["reason"]):
        raise ValueError(f"Unexpected worker outcome {counters}")
    if (run.returncode == 0) != (reason in {"complete","empty suffix"}):
        raise ValueError("Worker exit status differs from its diagnostic")
    words = []
    for row in run.stdout.splitlines():
        coeffs = list(map(int,row.split()))
        if len(coeffs) != n or coeffs[-len(suffix):] != suffix:
            raise ValueError("Unexpected fixed suffix")
        if not any(coeffs):
            continue
        word = list(map(int,(fmpz_mat([coeffs])*matrix).tolist()[0]))
        q,t0 = original.verify(word)
        if low <= q <= cap:
            words.append(dict(q=q,t0=t0,word=word))
    return words

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path)
    parser.add_argument("--blind",action="store_true",help="replay all 60 blind fibers and the guarded retry")
    args=parser.parse_args()

    pilot=json.loads(PILOT.read_bytes())
    original=Basis.read(gzip.decompress((SUBMISSIONS/"inputs"/(pilot["hnf"]+".hnf.gz")).read_bytes()))
    frame=gzip.decompress((HERE/"tour64.basis.gz").read_bytes())
    if original.sha != pilot["hnf"] or digest(frame) != pilot["basis_sha"]:
        raise ValueError("Basis or HNF does not match the receipt")
    rows=[list(map(int,line.split())) for line in frame.splitlines()]
    if len(rows) != original.rank or any(len(row) != original.rank for row in rows):
        raise ValueError("Expected a full square basis")
    for row in rows:
        original.verify(row)
    matrix=fmpz_mat(rows)
    if abs(matrix.det()) != original.column[0]:
        raise ValueError("Frame does not span the exact original lattice")
    lower=lower_form(matrix*matrix.transpose())
    verify_small_search_range(pilot["band"][1],*lower)
    words=replay(args.worker,matrix,lower,original,pilot["band"],pilot["suffix"],pilot["worker"])
    if words != [pilot["best"]]:
        raise ValueError("Incorrect physical pilot result")
    print(f"Verified pilot physical squared length {words[0]['q']}")

    if args.blind:
        blind=json.loads(BLIND.read_bytes())
        if blind["hnf"] != original.sha or blind["basis_sha"]["tour64"] != digest(frame) or blind["band"] != pilot["band"]:
            raise ValueError("Blind receipt refers to a different search")
        for fiber in blind["exact_fibers"]:
            words=replay(args.worker,matrix,lower,original,blind["band"],fiber["tail"],fiber["stats"])
            if min(words,key=lambda w:w["q"],default=None) != fiber["returned"]:
                raise ValueError("Blind return differs from its receipt")
        rerun=json.loads(RERUN.read_bytes())
        if rerun["parent_sha"] != digest(BLIND.read_bytes()):
            raise ValueError("Retry does not match the original blind receipt")
        words=replay(args.worker,matrix,lower,original,blind["band"],rerun["tail"],rerun["stats"])
        if words != rerun["verified_in_band"]:
            raise ValueError("Retry differs from its receipt")
        print(f"Verified {len(blind['exact_fibers'])} blind fibers and the guarded retry")

if __name__=="__main__":
    main()
