"""Materialized PARI rank-64 comparison on the certified full official shell."""
import argparse
import gzip
import hashlib
import json
import os
import platform
import shutil
import signal
import subprocess
from pathlib import Path
from time import monotonic, sleep

from flint import fmpz_mat
from compare_external import integers, pari_script, read_pari, run_child

HERE=Path(__file__).resolve().parent
CAP=4_906_283
STOCK=512
sha=lambda b: hashlib.sha256(b).hexdigest()


def run_with_cpu_limit(command, directory, wall_limit, cpu_limit):
    """Give GP a fresh POSIX CPU budget and collect that process's wait4 usage."""
    import resource

    def set_child_limit():
        resource.setrlimit(resource.RLIMIT_CPU, (cpu_limit, cpu_limit))
        signal.signal(signal.SIGXCPU, signal.SIG_DFL)

    start = monotonic()
    wall_timeout = False
    with (directory / "stdout.txt").open("wb") as out, (directory / "stderr.txt").open("wb") as err:
        child = subprocess.Popen(command, cwd=directory, stdin=subprocess.DEVNULL, stdout=out,
                                 stderr=err, start_new_session=True, preexec_fn=set_child_limit)
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if monotonic() - start >= wall_limit:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                    wall_timeout = True
                except ProcessLookupError:
                    pass
                _, status, usage = os.wait4(child.pid, 0)
                break
            sleep(0.2)
        child.returncode = os.waitstatus_to_exitcode(status)
    cpu = usage.ru_utime + usage.ru_stime
    cpu_stop = (not wall_timeout and child.returncode in (-signal.SIGXCPU, -signal.SIGKILL)
                and cpu >= cpu_limit - 1)
    return dict(returncode=child.returncode, timed_out=wall_timeout or cpu_stop,
                wall_timeout=wall_timeout, cpu_limit_reached=cpu_stop, cpu_limit_seconds=cpu_limit,
                wall_limit_seconds=wall_limit, wait4_user_seconds=usage.ru_utime,
                wait4_system_seconds=usage.ru_stime, process_cpu_seconds=cpu,
                process_wall_seconds=monotonic()-start)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("instance",type=Path)
    p.add_argument("destination",type=Path,help="New directory for raw events and checked result.")
    p.add_argument("--seconds",type=int,default=1800)
    p.add_argument("--cpu-seconds", type=int, help="also apply this POSIX process CPU limit to GP")
    p.add_argument("--gp",default="gp")
    args=p.parse_args()
    if not __debug__:raise RuntimeError("Enable assertions.")
    if args.seconds<1:raise ValueError("Positive wall limit required")
    if args.cpu_seconds is not None and (args.cpu_seconds < 1 or not hasattr(os, "wait4")):
        p.error("--cpu-seconds requires a positive limit and a POSIX wait4 implementation")
    exe=shutil.which(args.gp)
    if not exe: raise RuntimeError("gp was not found")
    started=monotonic();d=args.destination.resolve();d.mkdir(parents=True,exist_ok=False)
    source=HERE.parent/"rank64.json"
    cert=json.loads(source.read_bytes())
    raw=args.instance.read_bytes()
    assert sha(raw)==cert["input_sha256"]=="d21f6ff96cfcc14326d50c2d468d2998f74b81620ed4b181b80a261c2ed33826"
    hnf=[integers(s) for s in raw.splitlines()[:64]]
    assert all(len(row)==64 and row[1:]==[int(j==i) for j in range(1,64)] for i,row in enumerate(hnf))
    P=hnf[0][0]; a=-hnf[1][0]%P;powers=[pow(a,j,P) for j in range(64)]
    assert pow(a,64,P)==P-1
    basis=cert["basis"]
    assert abs(fmpz_mat(basis).det())==P
    assert all(len(v)==64 and sum(x*y for x,y in zip(v,powers))%P==0 for v in basis+hnf)
    g=pari_script(basis,f"{CAP}+.5",STOCK,True)
    path=d/"search.gp";path.write_text(g)
    result=dict(rank=64,cap=CAP,pari_radius_squared=f"{CAP}.5",
                stock_sign_pairs=STOCK,time_limit_seconds=args.seconds,
                input_sha256=sha(raw),certificate_sha256=sha(source.read_bytes()),
                basis_compact_json_sha256=sha(json.dumps(basis,separators=(",",":")).encode()),
                gp_sha256=sha(Path(exe).read_bytes()),script_sha256=sha(path.read_bytes()),
                platform=platform.platform(),python=platform.python_version(),
                wrapper_setup_seconds=round(monotonic()-started,4))
    command = [str(Path(exe).resolve()), "-fq", str(path)]
    if args.cpu_seconds is None:
        result.update(run_child(command, d, args.seconds))
    else:
        result.update(run_with_cpu_limit(command, d, args.seconds, args.cpu_seconds))
    out=(d/"stdout.txt").read_bytes();err=(d/"stderr.txt").read_bytes()
    terminated=result["timed_out"] or result["returncode"]!=0
    result.update(read_pari(basis,P,powers,d,out,terminated,CAP,STOCK,False))
    enc=(d/'encoded.txt').read_text().split();assert len(enc)==3
    entries,nonzero,bits=map(int,enc);assert entries==4096 and 0<nonzero<=entries and bits==256
    result.update(exact_gram_roundtrip_entries=entries,nonzero_real_entries=nonzero,
                  input_precision_bits=bits,stdout_sha256=sha(out),stderr_sha256=sha(err))
    expected=json.loads(gzip.decompress((HERE.parent/"shortest-vectors.json.gz").read_bytes()))["instances"]["darmstadt-rank64-seed0"]
    assert expected["squared_minimum"]==CAP and expected["signed_count"]==128 and expected["shell_sha256"]==cert["shell_sha256"]
    # Independently form the full expected orbit, even for an interrupted search.
    v=tuple(cert['public_word']); expected_set=set()
    for _ in range(128):
        expected_set.add(v);v=(-v[-1],*v[:-1])
    assert sorted(expected_set)==sorted(map(tuple,expected["vectors"]))
    if result["solver_returned"]:
        assert result["storage_limit_reached"] is False
        assert result["signed_set_sha256"]==cert["shell_sha256"]
        got=[]
        for line in out.splitlines():
            if line.startswith(b"V "):
                c=integers(line)
                assert len(c)==64
                v=tuple(sum(c[i]*basis[i][j] for i in range(64)) for j in range(64))
                assert sum(x*x for x in v)==CAP
                assert (v[0]-sum(v[j]*hnf[j][0] for j in range(1,64)))%P==0
                got.extend([v,tuple(-t for t in v)])
        assert len(got)==128 and set(got)==expected_set
        result["matches_complete_exact_shell"]=True
    else:
        result["matches_complete_exact_shell"]=None
        if not result["timed_out"]:raise RuntimeError("PARI stopped before returning a result; inspect transcript")
    result["end_to_end_seconds"]=round(monotonic()-started,4)
    (d/"result.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
if __name__=="__main__": main()
