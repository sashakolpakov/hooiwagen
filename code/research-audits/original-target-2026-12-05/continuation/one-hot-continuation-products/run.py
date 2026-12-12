"""Freeze and audit a public one-place continuation path at exact rational endpoints."""
import concurrent.futures
import hashlib
import json
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
TIMES=("0","1/281474976710656","1/16777216","1/4","1")


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def save(p,v):p.write_text(json.dumps(v,indent=2)+"\n")


def freeze():
    paths=[HERE/p for p in ("cases.json","protocol.json","manifest.json")]
    if any(p.exists() for p in paths):raise FileExistsError("Existing freeze")
    cases=[]
    for label,n,k,d in (("gaussian-equal-tracks",2,None,0),("quartic-binomial-k32",4,32,36),("quartic-binomial-k96",4,96,100)):
        for t in TIMES:
            cases.append({"label":label,"n":n,"bulk_precision_k":k,"d":d,"t":t})
    save(paths[0],cases)
    save(paths[1],{
        "scope":"Fixed exploratory input paths, not statistical coverage. All rank-two over dyadic fields, single exceptional conjugate pair, positive row update. Full-dimension simultaneous primal and dual span bottleneck; no universal lower bound on SVP or continuation.",
        "inputs":"Gaussian two-track row (1,1), w=2^96. Quartic two-track row (-2+X,1) exactly as in one_hot_fourier_place.py binomial-plane fixture, precision 32, and the same construction with precision 96. For source cap10 the published rule gives d=36/100, w=((2+X+X^-1)/3)^(16 d). For every t in 0,2^-48,2^-24,1/4,1 scale the positive update by t. The first case has only the designated place; quartic cases have a genuine second place.",
        "algorithm":"Exact transverse and kernel search in ring degree n via quadratic completion. Compute minimum in kernel by exact LLL+LDL bounded enumeration, then smallest point outside it by enumerating all projected vectors up to incumbent from a shortest projection plus exact affine CVP, charging all fibers. When kernel-first, its orbit and outside orbit attain all 2n successive minima with rank and energy checks. Otherwise enumerate complete fibered ball through kernel minimum and rank greedy by exact energy. Apply independently to G and G inverse. Gaussian rows also checked against analytic closed formula. 256M GP stack.",
        "work_and_failures":"One cold GP process per input/end point, 15s inclusive hard cap, at most two concurrent; no retries. Save all statuses, both full successive squared spectra and witnesses, product, largest coefficient bit height of reduced rational G entries, initial/outside/kernel ordering, projected words tested, affine CVPs, ellipsoid calls, search nodes, empty intervals, leaves, complete-enumeration entries, wall time. Enumeration of an entire physical ball through the largest minimum may be intrinsically output-large; quotient representatives avoid that work in the kernel-first branch.",
    })
    gp=Path(shutil.which('gp')).resolve()
    sources=[HERE/'run.py',HERE/'check.gp',*paths[:2],ROOT/'experiments/one_hot_fourier_place.py']
    save(paths[2],{"files":{str(p.relative_to(ROOT)):sha(p) for p in sources},"gp":str(gp),"gp_sha256":sha(gp)})


def solve(case,gp):
    started=perf_counter()
    p=subprocess.Popen([gp,'-fq','-s','256M',str(HERE/'check.gp')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    t=str(Fraction(case['t']))
    command=f"run({case['n']},{case['d']},{t});\n"
    try:
        out,err=p.communicate(command.encode(),timeout=max(.001,15-(perf_counter()-started)))
        status='error' if p.returncode or err.strip() else 'ok'
    except subprocess.TimeoutExpired:
        p.kill();out,err=p.communicate();status='timeout'
    report={**case,'status':status,'wall_seconds':perf_counter()-started,'stderr':err.decode(errors='replace')}
    if status=='ok':
        bits,product,pr,du=json.loads(out)
        keys='successive_squared_minima kernel_minimum outside_minimum outside_projection_words affine_CVPs ellipsoid_calls nodes empty_intervals leaves physical_words_if_enumerating_through_kernel witnesses'.split()
        report.update(gram_entry_bits=bits,product=product,primal=dict(zip(keys,pr,strict=True)),dual=dict(zip(keys,du,strict=True)))
    return report


def run():
    target=HERE/'results.json'
    if target.exists():raise FileExistsError("Existing ledger")
    mf=HERE/'manifest.json';m=json.loads(mf.read_text())
    for name,v in m['files'].items():assert sha(ROOT/name)==v
    assert sha(Path(m['gp']))==m['gp_sha256']
    cases=json.loads((HERE/'cases.json').read_text())
    results=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for v in pool.map(lambda c:solve(c,m['gp']),cases):
            results.append(v)
            save(target,{"manifest_sha256":sha(mf),"cases":results})
            print(v['label'],v['t'],v['status'],round(v['wall_seconds'],4),flush=True)


if __name__=='__main__':{'freeze':freeze,'run':run}[sys.argv[1]]()
