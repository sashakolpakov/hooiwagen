"""Frozen one-cut hidden-frame experiment. Python-flint and PARI/GP required.

freeze builds the public corpus and commits to inputs and code. run takes only
public input into each selector subprocess; the hidden audit is a later stage.
"""
import argparse
from ast import literal_eval
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256, shake_256
import json
from pathlib import Path
import platform
import os
from math import gcd
from random import Random
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz_mat as Mat
from hidden_quaternary_acquisition import graph, identity, integer, gp_literal, rows, scrambled

HERE = Path(__file__).resolve().parent
PFX = "hidden_frame_acquisition_"
N = 64
D = 2*N
TAG = "hidden-frame-one-cut-v1-2026-12-05"
BASE = "2100221320203021113312331223303203103331310210102323212212101133"
PROTOCOL = {
    "tag": TAG, "case_seconds": 60, "pari_seconds": 7, "jobs": 3,
    "historical_seeds": [314,315,316], "fresh_scrambles": list(range(3)), "fresh_lifts": list(range(8)),
    "public_input": "Only positive integral G and J in one scrambled integral basis. Start at L.",
    "distribution": "All cases share one certified distance-20 binary residue. Three historical and three fresh scramblings use the same quaternary slope. Eight fresh lifts take the base slope plus 2z from its homogeneous lift kernel over F2 with SHAKE256-derived free coordinates. No rejection or resampling.",
    "lll": "PARI qflllgram(H,1), setrand(1), certify the integral unimodular transform. No heuristic random restarts.",
    "proposals": "Score every positive reduced column and every sum and difference of two distinct columns exactly in H. Select 2 least columns and 2 least signed pairs, ties by column index, pair indices, then difference before sum. Consider each raw candidate's single pairing cut. Then saturate the scalar orbits seeded by the first column and first pair, in that order; reduce each restricted Gram and consider its best column and best pair.",
    "one_cut": "Divide by the two-part and then the remaining odd coordinate gcd, build the common annihilator modulo four of all J rotations in the original G. Record index, all-Gram-entry parity, divisibility by four, and verified square-lattice determinant condition separately.",
    "terminal": "Process the first two distinct even Gram kernels in each arm K and K+2L; share duplicate terminals in encounter order. On each, reduce Gkernel/2, score all columns and signed pairs for exact scaled energy 2 and close witnesses under J. Record partial witnesses. Certify a full frame only with 128 unsigned mutually orthogonal norm-four axes in the original metric. Full rank alone is insufficient. All squared-norm-four candidates in completed ambient and orbit rankings are also closed under J. No unrestricted rank-128 SVP or claim of a complete root-list subroutine.",
    "budgets": "60 wall seconds per selector subprocess, 7 per PARI call, no retry. Record in-flight stage and completed work on timeout. Each completed transformation and ranking records candidate counts and energy histograms. Every selected proposal and kernel receives a record. No use of hidden data to prune or rerun.",
    "endpoints": ["original squared energy strictly below 6 (certified weak-word success)",
                  "empirically safe original and divided words all in hidden frame with primitive last word",
                  "observed even raw kernel and K+2L, all true axes retained or lost, and independently verified recovered roots/complete original frame"],
}


def path(name):
    return HERE/(PFX + name + ".json")


def read(file):
    return json.loads(file.read_text())


def save(file, obj):
    file.parent.mkdir(parents=True, exist_ok=True)
    tmp=file.with_suffix(file.suffix+".tmp")
    tmp.write_text(json.dumps(obj,separators=(",",":"))+"\n")
    tmp.replace(file)


def hashfile(file):
    return sha256(file.read_bytes()).hexdigest()


def stream(kind,seed,count):
    return shake_256(f"{TAG}|{kind}|{seed}".encode("ascii")).digest(count)


def rotate(mask,j):
    return ((mask<<j)|(mask>>(N-j)))&((1<<N)-1)


def lift(seed):
    base=[int(c) for c in BASE]
    alpha=sum((x%2)<<i for i,x in enumerate(base))
    abar=sum(((alpha>>i)&1)<<((-i)%N) for i in range(N))
    # Column j of z*bar(alpha)+alpha*bar(z), plus the diagonal mod-eight row.
    col=[(rotate(abar,j)^rotate(alpha,(-j)%N))|((1^((alpha>>j)&1))<<N) for j in range(N)]
    equations=[sum(((col[j]>>i)&1)<<j for j in range(N)) for i in range(N+1)]
    pivots=[]
    for j in range(N):
        at=next((i for i in range(len(pivots),len(equations)) if (equations[i]>>j)&1),None)
        if at is None:
            continue
        k=len(pivots)
        equations[k],equations[at]=equations[at],equations[k]
        for i in range(len(equations)):
            if i!=k and ((equations[i]>>j)&1):
                equations[i]^=equations[k]
        pivots.append(j)
    free=[i for i in range(N) if i not in pivots]
    draw=int.from_bytes(stream("lift",seed,8),"little")
    z=sum(((draw>>k)&1)<<i for k,i in enumerate(free))
    for j,row in zip(pivots,equations):
        z|=((row&z).bit_count()%2)<<j
    assert all((row&z).bit_count()%2==0 for row in equations)
    return [(v+2*((z>>i)&1))%4 for i,v in enumerate(base)]


def fixtures():
    for seed in PROTOCOL["historical_seeds"]:
        yield f"historical-{seed}", [int(x) for x in BASE], seed
    for seed in PROTOCOL["fresh_scrambles"]:
        yield f"rescramble-{seed}", [int(x) for x in BASE], int.from_bytes(stream("rescramble",seed,8),"little")
    for seed in PROTOCOL["fresh_lifts"]:
        yield f"fresh-lift-{seed}", lift(seed), int.from_bytes(stream("lift-scramble",seed,8),"little")


def make_case(label,f,seed):
    assert [x%2 for x in f]==[int(x)%2 for x in BASE]
    assert sum(x*x for x in f)%8==7
    for k in range(1,N):
        assert sum(f[i]*f[(i+k)%N]*(1 if i+k<N else -1) for i in range(N))%4==0
    g,j=graph(N,f)
    t=rows(identity(D)); rng=Random(seed)
    for _ in range(3):
        order=rng.sample(range(D),D)
        for i,a in enumerate(order):
            b,sgn=order[(i+1)%D],rng.choice((-1,1))
            t[a]=[x+sgn*y for x,y in zip(t[a],t[b])]
    t=Mat(t)
    numer=Mat(D,D)
    for i in range(N):
        numer[i,i]=1
        numer[N+i,N+i]=4
        for k in range(N):
            numer[N+i,k]=f[(i-k)%N]*(1 if i>=k else -1)
    numer=numer*t
    G=t.transpose()*g*t; J=t.inv(integer=True)*j*t
    assert numer.transpose()*numer==4*G
    return {"id":label,"G":rows(G),"J":rows(J)},numer


def freeze():
    if any(path(k).exists() for k in ("manifest","protocol","inputs")):
        raise FileExistsError("Frozen inputs already exist")
    cases=[]
    for name,f,seed in fixtures():
        case,_=make_case(name,f,seed)
        if name.startswith("historical-"):
            oldg,oldj=scrambled(*graph(N,f),seed)
            assert rows(oldg)==case["G"] and rows(oldj)==case["J"]
        cases.append(case)
    save(path("protocol"),PROTOCOL);save(path("inputs"),cases)
    files=[Path(__file__).resolve(),HERE/"hidden_frame_distance.cpp", HERE/"hidden_quaternary_acquisition.py",
           HERE/"four_frame_graph_classes.py", HERE/"hidden_frame_lll.py", HERE/"hidden_frame_pairing_replay.py",
           path("protocol"),path("inputs")]
    import flint
    m={"before_outcomes":True,"case_ids":[x["id"] for x in cases],
       "python":platform.python_version(),"python_flint":flint.__version__,
       "gp_version":subprocess.check_output(["gp","--version-short"],text=True).strip(),
       "sha256":{p.name:hashfile(p) for p in files}}
    save(path("manifest"),m)
    print("manifest",hashfile(path("manifest")),flush=True)


def verify():
    m=read(path("manifest"))
    for name,expected in m["sha256"].items():
        if hashfile(HERE/name)!=expected:
            raise ValueError("Frozen file mismatch "+name)
    if read(path("protocol"))!=PROTOCOL:
        raise ValueError("Protocol mismatch")
    return m,hashfile(path("manifest"))


def vector(col):
    return [int(x) for x in col.entries()]


def col(mat,i):
    return Mat(mat.nrows(),1,[mat[k,i] for k in range(mat.nrows())])


def price(g,task):
    """Output original coordinate vectors (columns of U); record complete ranking work."""
    t=monotonic()
    task["lll_status"]="running"
    program="default(parisizemax,900000000);setrand(1);\nG="+gp_literal(g)+";\n" + (
        "B=qflllgram(G,1);print(vector(matsize(B)[1],i,Vec(B[i,])));\n")
    try:
        proc=subprocess.run(["gp","-q","-f"],input=program,text=True,capture_output=True,
                            timeout=PROTOCOL["pari_seconds"])
    except subprocess.TimeoutExpired:
        task.update(lll_status="timeout",lll_seconds=monotonic()-t)
        return None
    task["lll_seconds"]=monotonic()-t
    if proc.returncode or not proc.stdout.strip() or any("***" in l and "Warning" not in l for l in proc.stderr.splitlines()):
        task.update(lll_status="error",detail=proc.stderr[-600:])
        return None
    u=Mat(literal_eval(proc.stdout.strip().splitlines()[-1])); h=u.transpose()*g*u
    assert abs(u.det())==1
    d=h.nrows();diag=[int(h[i,i]) for i in range(d)]
    singles=sorted((diag[i],i) for i in range(d)); pairs=[]
    for i in range(d):
        for j in range(i+1,d):
            base=diag[i]+diag[j];term=2*int(h[i,j])
            pairs.extend(((base-term,i,j,-1),(base+term,i,j,1)))
    pairs.sort()
    task.update(lll_status="complete",dimension=d,columns=len(singles),pairs=len(pairs),
                column_histogram=dict(Counter(x[0] for x in singles)),pair_histogram=dict(Counter(x[0] for x in pairs)),
                best_column=singles[0],best_pair=pairs[0])
    return u,singles,pairs


def word(u,item):
    if len(item)==2:
        return col(u,item[1])
    return col(u,item[1])+item[3]*col(u,item[2])


def orbit(w,j,n):
    cols=[]
    for _ in range(n):
        cols.append(vector(w)); w=j*w
    return Mat(cols).transpose()


def pairing(w,g,j):
    halves=0
    while all(int(x)%2==0 for x in w.entries()):
        w=Mat(D,1,[int(x)//2 for x in w.entries()]); halves+=1
    odd_content=gcd(*map(abs,vector(w)))
    if odd_content>1:
        w=integer(w/odd_content)
    o=orbit(w,j,N)
    checks=Mat([[int(x)%4 for x in row] for row in (o.transpose()*g).tolist()])
    generators=Mat(rows(4*identity(D))+rows(checks))
    hnf=generators.hnf()
    b=Mat([r for r in rows(hnf) if any(r)])
    k=integer(4*b.inv())
    idx=abs(int(k.det()))
    assert all(int(x)%4==0 for x in (checks*k).entries()) and idx*abs(int(b.det()))==4**D
    assert integer(k.inv()*j*k).nrows()==D
    kg=k.transpose()*g*k
    return k,kg,{"word_after_halving":vector(w),"halvings":halves,"odd_content":odd_content,"index":idx,
                 "even_gram":all(int(x)%2==0 for x in kg.entries()),
                 "cube_determinant_condition":idx==4**N and all(int(x)%4==0 for x in kg.entries())}


def saturated_orbit(w,j):
    o=orbit(w,j,N); h=o.hnf()
    basis=Mat([r for r in rows(h) if any(r)])
    if basis.nrows()!=N:
        raise ArithmeticError("Unexpected rational scalar-orbit dimension")
    s=integer(o*basis.inv())
    assert s*basis==o
    return s


def signed(w):
    v=tuple(vector(w))
    return min(v,tuple(-x for x in v))


def add_axes(store,w,g,j):
    if signed(w) in store or int((w.transpose()*g*w)[0,0])!=4:
        return
    for _ in range(N):
        store.add(signed(w)); w=j*w


def select(case,log):
    g,j=Mat(case["G"]),Mat(case["J"])
    r={"id":case["id"],"status":"running","phase":"initial","tasks":[],"proposals":[],"kernels":[]}
    cached={}; kernel_matrices=[]; axes=set()
    started=monotonic()
    def checkpoint(phase):
        r["phase"]=phase;r["elapsed_seconds"]=monotonic()-started
        r["axes_unsigned"]=[list(x) for x in sorted(axes)]
        save(log,r)
    def task(name):
        t={"name":name,"status":"running"};r["tasks"].append(t);checkpoint(name);return t
    def consider(w,branch,grade):
        assert grade==(w.transpose()*g*w)[0,0]
        rec={"branch":branch,"grade":grade,"word":vector(w),"status":"cut_running"}
        r["proposals"].append(rec);checkpoint(branch+" cut")
        add_axes(axes,w,g,j)
        k,kg,detail=pairing(w,g,j)
        def register(basis,kind):
            h=basis.transpose().hnf()
            c=Mat([z for z in rows(h) if any(z)]).transpose()
            fingerprint=sha256(str(c.tolist()).encode()).hexdigest()
            if fingerprint not in cached:
                cached[fingerprint]=len(kernel_matrices)
                form=c.transpose()*g*c
                even=all(int(x)%2==0 for x in form.entries())
                kernel_matrices.append((c,form))
                r["kernels"].append({"fingerprint":fingerprint,"basis":rows(c),"even":even,"kinds":[],
                                     "status":"awaiting_terminal" if even else "odd_gram"})
            idx=cached[fingerprint]
            if kind not in r["kernels"][idx]["kinds"]:
                r["kernels"][idx]["kinds"].append(kind)
            return idx
        raw=register(k,"raw")
        larger=Mat(rows(k.transpose())+rows(2*identity(D))).transpose()
        paired=register(larger,"plus_2L")
        rec.update(detail,kernel=raw,plus_kernel=paired,status="complete")
        checkpoint(branch+" complete")
    first=task("ambient LLL")
    ranked=price(g,first)
    if ranked is None:
        first["status"]="failed";r["status"]="ambient_lll_failure";checkpoint("finished");return
    first["status"]="complete"
    u,singles,pairs=ranked
    for item in singles+pairs:
        if item[0]==4:
            add_axes(axes,word(u,item),g,j)
    first["unsigned_axes_from_all_norm_four"]=len(axes)
    for arm,items in (("column",singles),("pair",pairs)):
        for i,item in enumerate(items[:2]):
            consider(word(u,item),arm+str(i),item[0])
    for arm,item in (("column",singles[0]),("pair",pairs[0])):
        t=task("saturated orbit "+arm)
        s=saturated_orbit(word(u,item),j)
        t["saturation"]="complete";checkpoint(t["name"]+" LLL")
        ranked=price(s.transpose()*g*s,t)
        if ranked is None:
            t["status"]="lll_failed";continue
        su,cs,ps=ranked;t["status"]="complete"
        located=set()
        for candidate in cs+ps:
            if candidate[0]==4:
                add_axes(located,s*word(su,candidate),g,j)
        axes.update(located);t["unsigned_axes_from_all_norm_four"]=len(located)
        for name,i in (("column",cs[0]),("pair",ps[0])):
            consider(s*word(su,i),"orbit-"+arm+"-"+name,i[0])
    eligible=set()
    for kind in ("raw","plus_2L"):
        eligible.update([i for i,rec in enumerate(r["kernels"]) if rec["even"] and kind in rec["kinds"]][:2])
    for i,(k,kg) in enumerate(kernel_matrices):
        info=r["kernels"][i]
        if not info["even"]:
            continue
        if i not in eligible:
            info["status"]="terminal_budget";continue
        name=f"terminal kernel {i}"
        t=task(name)
        reduced=integer(kg/2)
        ranked=price(reduced,t)
        if ranked is None:
            info["status"]="terminal_lll_failed";t["status"]="failed";continue
        cu,cs,ps=ranked
        local=set()
        for item in cs+ps:
            if item[0]==2:
                add_axes(local,k*word(cu,item),g,j)
        axes.update(local)
        info.update(status="priced",unsigned_roots=[list(x) for x in sorted(local)])
        t["status"]="complete";checkpoint(name+" complete")
    if len(axes)==D:
        z=Mat([list(x) for x in sorted(axes)])
        r["certified_orthogonal_frame"]=z*g*z.transpose()==4*identity(D)
    else:
        r["certified_orthogonal_frame"]=False
    r["status"]="complete";checkpoint("finished")


def worker_process(case,directory):
    file=directory/(case["id"]+".json")
    started=monotonic()
    proc=subprocess.Popen([sys.executable,"-B",str(Path(__file__).resolve()),"worker","--checkpoint",str(file)],
                         stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
    expired=False
    try:
        _,errors=proc.communicate(json.dumps(case),timeout=PROTOCOL["case_seconds"])
    except subprocess.TimeoutExpired:
        expired=True
        os.killpg(proc.pid,signal.SIGKILL)
        _,errors=proc.communicate()
    rec=read(file) if file.is_file() else {"id":case["id"],"phase":"initialization","proposals":[],"tasks":[],"kernels":[]}
    if expired: rec["status"]="case_timeout"
    elif proc.returncode: rec.update(status="error",detail=errors[-1800:])
    rec["process_seconds"]=monotonic()-started
    return rec


def divisible(matrix,k):
    return all(int(x)%k==0 for x in matrix.entries())


def audit(case,numer,rec):
    g,j=Mat(case["G"]),Mat(case["J"])
    frame=integer(4*numer.inv())
    truth={signed(col(frame,i)) for i in range(D)}
    assert len(truth)==D and frame.transpose()*g*frame==4*identity(D)
    found={tuple(v) for v in rec.get("axes_unsigned",[])}
    assert found<=truth
    proposals=[]
    for candidate in rec["proposals"]:
        w=Mat(D,1,candidate["word"])
        assert (w.transpose()*g*w)[0,0]==candidate["grade"]
        safe=True;halves=0
        while True:
            safe=safe and divisible(numer*w,4)
            if not divisible(w,2):break
            w=integer(w/2);halves+=1
        odd=gcd(*map(abs,vector(w)))
        w=integer(w/odd)
        safe=safe and divisible(numer*w,4)
        row={"branch":candidate["branch"],"grade":candidate["grade"],"certified_grade":candidate["grade"]<6,
             "all_divisions_in_frame":safe,"primitive_last_word":gcd(*map(abs,vector(w)))==1,
             "halvings":halves,"odd_content":odd}
        if candidate["status"]=="complete":
            assert vector(w)==candidate["word_after_halving"] and halves==candidate["halvings"]
            row.update(kernel=candidate["kernel"],plus_kernel=candidate["plus_kernel"])
        proposals.append(row)
    kernels=[]
    for cut in rec["kernels"]:
        k=Mat(cut["basis"]); inv=k.inv(); values,den=(inv*frame).numer_denom()
        count=sum(divisible(col(values,i),int(den)) for i in range(D))
        idx=abs(int(k.det()));s=idx.bit_length()-1
        assert idx==1<<s and 0<=s<=2*N
        kg=k.transpose()*g*k
        assert divisible(kg,2)==cut["even"]
        true_stage=False
        if count==D:
            # F and pi^s L generate the comparison lattice, which has the same index.
            _,division=(inv*(identity(D)-j)**s).numer_denom()
            true_stage=(division==1)
            assert true_stage
        roots={tuple(x) for x in cut.get("unsigned_roots",[])}
        assert roots<=truth
        kernels.append({"index_exponent":s,"axes_retained_unsigned":count,"true_chain_stage":true_stage,
                        "even_gram":cut["even"],"terminal_status":cut["status"],"unsigned_roots_found":len(roots)})
    for p in proposals:
        if p["all_divisions_in_frame"] and "kernel" in p:
            k=kernels[p["kernel"]];plus=kernels[p["plus_kernel"]]
            assert k["even_gram"] and k["true_chain_stage"] and k["index_exponent"]>=N+1
            assert plus["even_gram"] and plus["true_chain_stage"] and plus["index_exponent"]==N
    return {"id":case["id"],"status":rec["status"],"last_phase":rec["phase"],"proposals":proposals,"kernels":kernels,
            "unsigned_axes_found":len(found),"full_hidden_frame":found==truth,
            "public_full_orthogonality_check":rec.get("certified_orthogonal_frame",False),
            "process_seconds":rec["process_seconds"]}


def run(out):
    manifest,fingerprint=verify()
    cases=read(path("inputs"))
    if [x["id"] for x in cases]!=manifest["case_ids"]:
        raise ValueError("Public case list differs from freeze")
    selector=out/(PFX+"selector.json");evaluation=out/(PFX+"evaluation.json")
    if selector.exists() or evaluation.exists(): raise FileExistsError("Use a new output directory")
    result={}
    with TemporaryDirectory(prefix="frame-selector-") as scratch, ThreadPoolExecutor(max_workers=PROTOCOL["jobs"]) as pool:
        work={pool.submit(worker_process,c,Path(scratch)):c["id"] for c in cases}
        for future in as_completed(work):
            name=work[future]
            try:
                row=future.result()
            except Exception as exc:
                row={"id":name,"status":"worker_error","phase":"worker","detail":repr(exc),
                     "proposals":[],"kernels":[],"tasks":[],"process_seconds":0}
            result[name]=row
            save(selector,{"manifest_sha256":fingerprint,"cases":[result[c["id"]] for c in cases if c["id"] in result]})
            print(name,row["status"],row["phase"],flush=True)
    audited=[]
    for record in fixtures():
        case,numer=make_case(*record)
        assert case==next(c for c in cases if c["id"]==case["id"])
        audited.append(audit(case,numer,result[case["id"]]))
        print("audited",case["id"],flush=True)
    save(evaluation,{"manifest_sha256":fingerprint,"cases":audited})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("freeze","verify","worker","run"))
    parser.add_argument("--checkpoint",type=Path)
    parser.add_argument("--output-dir",type=Path,default=HERE)
    opts=parser.parse_args()
    if opts.mode=="freeze": freeze()
    elif opts.mode=="verify": print(verify()[1])
    elif opts.mode=="worker": select(json.load(sys.stdin),opts.checkpoint)
    else: run(opts.output_dir)
