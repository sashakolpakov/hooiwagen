"""Run a checked single-thread original-author GaussSieve on an original row basis."""
import argparse
import gzip
import hashlib
import json
import os
import re
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
sha=lambda b: hashlib.sha256(b).hexdigest()

def basis_rows(raw):
    return [list(map(int,re.findall(rb"-?\d+",r))) for r in re.findall(rb"\[([^\[\]]+)\]",raw)]

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case",choices=("control","hard"))
    ap.add_argument("exe",type=Path)
    ap.add_argument("instance",type=Path,help="Official raw challenge file matching the selected case")
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    if not __debug__: raise RuntimeError("Enable assertions.")
    start=time.monotonic();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()): raise ValueError("Output directory must be empty")
    data=args.instance.read_bytes()
    input_sha=sha(data)
    if args.case=="hard":
        seconds=840; n=256; goal=731054362
        assert input_sha=="c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71"
        raw=gzip.decompress((HERE.parent/"hnf-bkz40.fplll.gz").read_bytes())
        assert sha(raw)=="b8275be7fff34a23a1e50f74314e938a8ab54c5a4ef275b28b310d9cea91d612"
        basis=basis_rows(raw)
    else:
        seconds=60; n=16; goal=0
        assert input_sha=="c1b428171dacd7306a2ae19e99d574fc89e30707ad439eab5032e7db2c3c03ea"
        raw=gzip.decompress((HERE/"gauss_control_basis.txt.gz").read_bytes())
        assert sha(raw)=="3470757c1ca8fde971ca575f641b114844202b082000918a6c703dddf4ce2661"
        basis=basis_rows(raw)
        for j in range(0,n,2):
            x,y=basis[j:j+2]
            basis[j]=[2*z+3*t for z,t in zip(x,y)]
            basis[j+1]=[z+2*t for z,t in zip(x,y)]
        assert min(sum(t*t for t in x) for x in basis)>1711513
    lines=data.splitlines()
    p=int(re.search(rb"\d+",lines[0])[0]);a=-int(re.search(rb"-?\d+",lines[1])[0])%p
    powers=[pow(a,k,p) for k in range(n)]
    assert pow(a,n,p)==p-1 and len(basis)==n
    def verified(v):
        return len(v)==n and sum(x*y for x,y in zip(v,powers))%p==0
    assert all(verified(v) for v in basis) and abs(fmpz_mat(basis).det())==p
    sent=("["+"\n".join("["+" ".join(map(str,v))+"]" for v in basis)+"]\n").encode()
    best_row=min(sum(x*x for x in v) for v in basis)
    prep=time.monotonic()-start
    with tempfile.TemporaryDirectory() as td:
        src=Path(td)/"basis.ntl";src.write_bytes(sent)
        tick=time.monotonic()
        with (out/"output.log").open("wb") as log:
            cp=subprocess.run([str(args.exe.resolve()),"-f",str(src),"-g",str(goal),"-v"],
                  stdout=log,stderr=subprocess.STDOUT,
                  env={**os.environ,"GS_BUDGET":str(seconds),"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1"},
                  timeout=seconds+130)
        search_wall=time.monotonic()-tick
    report=(out/"output.log").read_text()
    cp.check_returncode()
    def match(pattern):
        m=re.search(pattern,report,re.MULTILINE);assert m,pattern;return m.group(1)
    records=[]
    for m in re.finditer(r'^candidate (init|new) (\d+) \[([-0-9\s]+)\]$',report,re.MULTILINE):
        w=list(map(int,m.group(3).split())); q=int(m.group(2))
        assert verified(w) and sum(x*x for x in w)==q>0
        records.append({"stage":m.group(1),"squared_norm":q})
    last=list(map(int,match(r"^Best vector = \[([-0-9\s]+)\]$").split()))
    best=int(match(r"^Square norm = (\d+)$"))
    assert verified(last) and sum(x*x for x in last)==best
    assert records and min(r["squared_norm"] for r in records)==best
    if args.case=="control":
        assert best==1711513
    usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    res={"case":args.case,"dimension":n,"sieving_dimension":n,"ambient_dimension":n,
         "official_sha256":input_sha,"starting_basis_file_sha256":sha(raw),
         "sent_basis_sha256":sha(sent),"checked_determinant_abs_matches_index":True,
         "starting_row_minimum_squared":best_row,"reported_records_verified":records,
         "best_original_squared_norm":best,"best_original_word":last,
         "reason":match(r"^stop (\w+)$"),"sieve_budget_seconds":seconds,
         "sieve_seconds":float(match(r"^sieve_seconds ([\d.e+-]+)$")),
         "iterations":int(match(r"^Number of iterations = (\d+)$")),
         "collisions":int(match(r"^Number of collisions = (\d+)$")),
         "maximum_list":int(match(r"^Maximum list size = (\d+)$")),
         "one_thread":True,"rng_seed":2560512,
         "preparation_seconds":round(prep,4),"solver_process_seconds":round(search_wall,4),
         "total_wall_seconds":round(time.monotonic()-start,4),"solver_user_seconds":round(usage.ru_utime,4),
         "solver_system_seconds":round(usage.ru_stime,4),"solver_peak_rss_bytes":usage.ru_maxrss if sys.platform=="darwin" else 1024*usage.ru_maxrss,
         "output_sha256":sha((out/"output.log").read_bytes()),"bin_sha256":sha(args.exe.read_bytes())}
    (out/"result.json").write_text(json.dumps(res,indent=2)+"\n")
    print(args.case,best,res["iterations"],res["reason"],res["total_wall_seconds"],flush=True)

def verify_saved(instance, case):
    raw=Path(instance).read_bytes()
    record=json.loads((HERE/"gauss_results.json").read_text())["cases"][case]
    assert sha(raw)==record["official_sha256"]
    n=record["dimension"]
    h=[list(map(int,re.findall(rb"-?\d+",line))) for line in raw.splitlines()[:n]]
    assert all(len(v)==n and v[1:]==[int(j==i) for j in range(1,n)] for i,v in enumerate(h))
    for v in record["reported_original_words"]:
        w=v["coefficients"]
        assert len(w)==n and sum(t*t for t in w)==v["squared_norm"]>0
        assert (w[0]-sum(w[j]*h[j][0] for j in range(1,n)))%h[0][0]==0
    assert record["best_original_squared_norm"] == min(v["squared_norm"] for v in record["reported_original_words"])
    if case=="control":
        shell=json.loads(gzip.decompress((HERE.parent/"shortest-vectors.json.gz").read_bytes()))
        values=shell["instances"]["darmstadt-rank16-seed0"]["vectors"]
        assert any(v["coefficients"] in values for v in record["reported_original_words"])
    print(case, "verified",len(record["reported_original_words"]),"records; best",record["best_original_squared_norm"])

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Enable assertions.")
    if len(sys.argv)>1 and sys.argv[1]=="verify":
        cmd=argparse.ArgumentParser(description="Verify saved vectors using the literal official HNF")
        cmd.add_argument("case",choices=("control","hard"))
        cmd.add_argument("instance",type=Path)
        args=cmd.parse_args(sys.argv[2:])
        verify_saved(args.instance,args.case)
    else:
        main()
