"""Compare one proved SVP result with a complete shell on official seed-zero inputs."""
import argparse
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import sys
import tempfile
import time
from urllib.parse import urlencode
from urllib.request import urlopen
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SITE = "https://www.latticechallenge.org/ideallattice-challenge/"


def numbers(line):
    return list(map(int, re.findall(rb"-?\d+", line)))


def encode(rows):
    return ("[" + "\n".join("["+" ".join(map(str,row))+"]" for row in rows) + "]\n").encode()


def shell_hash(words):
    return sha256(json.dumps(sorted(words), separators=(",", ":")).encode()).hexdigest()


def get_input(n, directory, download, expected):
    name = f"ideallatticedim{n}index{2*n}seed0.txt"
    path = directory / name
    if download:
        if n == 64:
            with urlopen(SITE+"download/ideallatticedim64.zip", timeout=60) as response:
                with ZipFile(io.BytesIO(response.read())) as archive:
                    raw = archive.read(name)
        else:
            post = urlencode(dict(dimension=2*n, seed=0, sent="true")).encode()
            with urlopen(SITE+"generator.php", data=post, timeout=60) as response:
                raw = response.read()
    else:
        raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"Official instance digest mismatch for {name}")
    if download:
        path.write_bytes(raw)
    return path


def proved_svp(rows):
    run = subprocess.run(["fplll","-a","svp","-m","proved","-of","s"], input=encode(rows),
                         capture_output=True, check=True)
    return numbers(run.stdout)


def bkz(rows, block, tours):
    result = subprocess.run(["fplll","-a","bkz","-b",str(block),"-bkzmaxloops",str(tours),"-of","b"],
                            input=encode(rows), capture_output=True)
    if result.returncode not in (0,8):
        raise RuntimeError(result.stderr.decode())
    return [numbers(line) for line in result.stdout.splitlines() if numbers(line)]


def worker(n, arm, path, binary):
    from flint import fmpz_mat
    from public_forms import lower_form, verify_small_search_range
    raw = path.read_bytes()
    data = json.loads((HERE/"public-svp-results.json").read_text())["inputs"][str(n)]
    assert sha256(raw).hexdigest() == data["input_sha256"]
    lines = raw.splitlines()
    rows = [numbers(line) for line in lines[:n]]
    index = rows[0][0]
    assert index > 1 and numbers(lines[n+1]) == [n,2*n,0]
    assert all(len(row)==n and row[1:]==[int(i==j) for j in range(1,n)] for i,row in enumerate(rows))
    powers = [pow(-rows[1][0],j,index) for j in range(n)]
    def grade(word):
        assert len(word)==n and any(word)
        assert (word[0]-sum(word[j]*rows[j][0] for j in range(1,n))) % index == 0
        assert sum(x*a for x,a in zip(word,powers)) % index == 0
        return sum(x*x for x in word)
    def verify_basis(b):
        assert len(b)==n and abs(fmpz_mat(b).det())==index
        assert all(grade(row)>0 for row in b)
    if n==64:
        cert = json.loads((HERE/"rank64.json").read_text())
        basis, public = cert["basis"], cert["public_word"]
        verify_basis(basis)
        cap = grade(public)
        if arm=="fplll":
            coords=(fmpz_mat([public])*fmpz_mat(basis).inv()).entries()
            assert all(x.denominator==1 for x in coords)
            k=max(i for i,x in enumerate(coords) if abs(x)==1)
            injected=[public]+basis[:k]+basis[k+1:]
            verify_basis(injected)
            basis = bkz(injected,32,4)
            verify_basis(basis)
    else:
        basis = bkz(rows,min(20,n),2)
        verify_basis(basis)
        cap = min(map(grade,basis))
    if arm=="fplll":
        word=proved_svp(basis)
        value=grade(word)
        assert value == data["squared_minimum"]
        return dict(squared_minimum=value, word=word)
    matrix = fmpz_mat(basis)
    scale, weights, triangular = lower_form(matrix*matrix.transpose())
    if n==64:
        from public_forms import orbit_weights
        from rank64 import replay
        extra,width = orbit_weights(matrix,cap,weights)
        report = replay(path,binary,{**cert,"scale":scale,"lower_weights":weights,
                                     "triangular":triangular,"orbit_weights":extra})
        return {**report, "fit_width":width}
    verify_small_search_range(cap,scale,weights,triangular)
    payload = [f"{n} {scale} {cap} 1600000000", " ".join(map(str,weights))]
    payload.extend(" ".join(map(str,triangular[i][i:])) for i in range(n))
    run = subprocess.run([binary], input="\n".join(payload), text=True,
                         capture_output=True,check=True)
    nodes, leaves = map(int,run.stderr.split())
    candidates=[list(map(int,s.split())) for s in run.stdout.splitlines()]
    assert len(candidates)==leaves and all(len(c)==n for c in candidates)
    words=[]
    best=cap
    for coeff in candidates:
        if not any(coeff):
            continue
        w=[int(x) for x in (fmpz_mat([coeff])*matrix).tolist()[0]]
        value=grade(w)
        if value<best:
            words = []
            best = value
        if value==best:
            words.extend((w,[-x for x in w]))
    digest=shell_hash(words)
    assert best == data["squared_minimum"]
    assert len(words) == data["shell_size"] and digest == data["shell_sha256"]
    return dict(squared_minimum=best, shell_size=len(words), shell_sha256=digest,
                nodes=nodes, leaves=leaves, word=min(words))


def trial(n, arm, path, binary, limit):
    start=time.perf_counter()
    cmd=[sys.executable,__file__,"--worker",str(n),arm,str(path),str(binary)]
    proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
    try:
        out,err=proc.communicate(timeout=limit)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid,signal.SIGKILL)
        proc.communicate()
        return dict(rank=n,arm=arm,status="timeout",wall_seconds=time.perf_counter()-start)
    elapsed=time.perf_counter()-start
    if proc.returncode:
        raise RuntimeError(err.decode())
    return dict(rank=n,arm=arm,status="completed",wall_seconds=elapsed,**json.loads(out))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranks",type=int,choices=(16,32,64),nargs="+",default=(16,32,64))
    parser.add_argument("--method", choices=("shell", "svp"),
                        help="Run just the complete-shell method or just the one-vector method")
    parser.add_argument("--seconds", type=int,
                        help="Wall limit per worker; defaults to 60 seconds at small ranks and 240 at rank 64")
    parser.add_argument("--input-dir",type=Path,help="Directory with extracted official input files; default downloads")
    parser.add_argument("--fetch-only", type=Path, metavar="DIRECTORY",
                        help="Save the verified official inputs for the selected ranks and exit")
    parser.add_argument("--output",type=Path)
    parser.add_argument("--worker",nargs=4,help=argparse.SUPPRESS)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    if args.worker:
        n,arm,instance,binary=args.worker
        print(json.dumps(worker(int(n),arm,Path(instance),Path(binary))))
        return
    if args.seconds is not None and args.seconds < 1:
        parser.error("--seconds must be a positive integer")
    for key in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key]="1"
    inputs=json.loads((HERE/"public-svp-results.json").read_text())["inputs"]
    if args.fetch_only:
        if args.input_dir or args.output or args.method or args.seconds:
            parser.error("--fetch-only accepts --ranks and its download directory")
        args.fetch_only.mkdir(parents=True, exist_ok=True)
        for n in args.ranks:
            print(get_input(n, args.fetch_only, True, inputs[str(n)]["input_sha256"]))
        return
    native = "-mcpu=native" if platform.machine().lower() in ("arm64", "aarch64") else "-march=native"
    version = subprocess.check_output(["fplll", "--version"], text=True).splitlines()[0]
    record = dict(platform=platform.platform(), fplll=version, method=args.method,
                  requested_seconds=args.seconds, compiler=os.environ.get("CXX", "c++"),
                  compiler_flags=["-O3", native, "-std=c++17"], trials=[])
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        for n in args.ranks:
            path=get_input(n,args.input_dir or tmp,args.input_dir is None,inputs[str(n)]["input_sha256"])
            source=HERE/("orbit.cpp" if n==64 else "closed_ball.cpp")
            binary=tmp/source.stem
            command = [record["compiler"], *record["compiler_flags"], str(source), "-o", str(binary)]
            subprocess.run(command, check=True)
            for rep in range(1 if n==64 else 3):
                arms = ("fplll", "project") if rep % 2 == 0 else ("project", "fplll")
                if args.method:
                    arms = ("project",) if args.method == "shell" else ("fplll",)
                limit = args.seconds or (240 if n == 64 else 60)
                for arm in arms:
                    result=trial(n,arm,path,binary,limit)
                    record["trials"].append(dict(repeat=rep+1,**result))
                    if args.output:
                        args.output.write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record,indent=2))

if __name__=="__main__":
    main()
