"""Run only frozen public inputs, then compare selected matrices to held-out truths."""
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
from subprocess import PIPE, Popen, TimeoutExpired
from time import perf_counter

from sympy import Matrix, eye, ilcm

HERE=Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gp_matrix(rows):
    return "["+";".join(",".join(str(x) for x in row) for row in rows)+"]"


def all_records(out):
    lines=out.splitlines(keepends=True)
    return [json.loads(line) for line in lines if line.endswith(b"\n")]


def select(pub, gp):
    started=perf_counter()
    program=f"decode({gp_matrix(pub['gram'])},{gp_matrix(pub['action'])});\n"
    proc=Popen([gp,"-q","-f","-s","256M",str(HERE/"selector.gp")],stdin=PIPE,stdout=PIPE,stderr=PIPE)
    status="completed"
    try:
        out,err=proc.communicate(program.encode("ascii"),timeout=max(.001,30-(perf_counter()-started)))
        if proc.returncode!=0 or err.strip(): status="error"
    except TimeoutExpired:
        proc.kill()
        out,err=proc.communicate()
        status="timeout"
    elapsed=perf_counter()-started
    rec={"id":pub["id"],"status":status,"public_gp_seconds":elapsed,"diagnostic":err.decode(errors="replace")}
    blocks=all_records(out)
    if not blocks:
        assert status!="completed"
        return rec,[]
    summary,*points=blocks
    fields="visit_nodes dead_internal_nodes ball_count pair_span_rank first_projection_rank columns_tested independent_indices every_graph_equation_count recovered_gram".split()
    rec.update(dict(zip(fields,summary,strict=True)))
    rec["received_prices"]=len(points)
    if status=="completed":
        assert rec["ball_count"]==len(points)
        if not rec["recovered_gram"]: rec["status"]="no-full-verified-graph"
    return rec,points


def verify(case, points, truth):
    t=perf_counter()
    B=Matrix(truth["B"]);H=Matrix(truth["native_H"]);G0=B.T*B
    assert G0==Matrix(truth["G0"])
    # Original public coordinates -> integer ambient coefficients. On the
    # true graph the second pair coordinate is B^t*b/2, for b=B*u.
    ga=[[int(x) for x in row] for row in G0.tolist()]
    basis=B.tolist();basis=[[int(x) for x in row] for row in basis]
    assert B.T*H*B==Matrix(case["gram"])
    W=H/120+30*H.inv()-Fraction(49,50)*eye(8)
    D=int(ilcm(*[x.q for x in W]));wn=[[int(z*D) for z in row] for row in W.tolist()]
    energies=Counter()
    all_words=set()
    truth_graph_count=0;price_check_count=0
    for word,num,den in points:
        assert len(word)==16
        u,z=word[:8],word[8:]
        on_graph=all(2*z[i]==sum(x*y for x,y in zip(ga[i],u)) for i in range(8))
        if on_graph:
            truth_graph_count+=1
            b=[sum(x*y for x,y in zip(row,u)) for row in basis]
            price_num=sum(b[i]*b[j]*wn[i][j] for i in range(8) for j in range(8))
            assert price_num*den==num*D
            price_check_count+=1
        q=Fraction(num,den)
        assert 0<=q<=Fraction(9,50)
        energies[q]+=1
        all_words.add(tuple(word))
    cube_axes=[]
    for i in range(8):
        u=2*B.inv()[:,i];z=B.T[:,i]
        assert all(x.is_Integer for x in [*u,*z])
        cube_axes.extend(tuple(s*int(x) for x in [*u,*z]) for s in (1,-1))
    return {"matches_heldout_G0":G0==Matrix(case.get("recovered_gram",[])),
            "all_signed_doubled_axes_present_out_of_16":sum(x in all_words for x in cube_axes),
            "true_graph_points":truth_graph_count,"independently_verified_native_prices":price_check_count,
            "number_of_distinct_prices":len(energies),"price_histogram":{str(q):energies[q] for q in sorted(energies)},
            "evaluation_seconds":perf_counter()-t}


def main():
    target=HERE/"results.json";ledger=HERE/"points.jsonl"
    if target.exists() or ledger.exists(): raise FileExistsError("Existing results")
    mf=HERE/"manifest.json";manifest=json.loads(mf.read_text())
    for name,digest in manifest["sha256"].items(): assert sha(HERE/name)==digest
    gp=manifest["gp_executable"];assert sha(Path(gp))==manifest["gp_sha256"]
    public=json.loads((HERE/"public.json").read_text())
    allresults=[select(case,gp) for case in public]  # all selection first
    reference={c["id"]:c for c in json.loads((HERE/"verification-only.json").read_text())}
    reports=[]
    with ledger.open("x") as fp:
        for pub,(rec,points) in zip(public,allresults):
            for word,num,den in points:
                fp.write(json.dumps([pub["id"],word,num,den],separators=(",",":"))+"\n")
            truth=reference[pub["id"]]
            if rec["status"]=="completed":
                rec["verification"]=verify({**pub,**rec},points,truth)
            reports.append(rec)
            print(pub["id"],rec["status"],rec.get("ball_count"),rec.get("pair_span_rank"),rec.get("verification",{}).get("matches_heldout_G0"),flush=True)
    target.write_text(json.dumps({"manifest_sha256":sha(mf),"pair_records_sha256":sha(ledger),"cases":reports},indent=2)+"\n")


if __name__=="__main__":
    main()
