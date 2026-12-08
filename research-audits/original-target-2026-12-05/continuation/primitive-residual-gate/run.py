"""Freeze and verify primitive residuals in exact fractional image ideals."""
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from time import perf_counter

HERE=Path(__file__).resolve().parent


def save(p,v):p.write_text(json.dumps(v,indent=2)+"\n")


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def freeze():
    files=[HERE/k for k in ["cases.json","protocol.json","manifest.json"]]
    if any(p.exists() for p in files):raise FileExistsError("Existing freeze")
    cases=[]
    for n,p,g in [(4,17,None),(32,193,94)]:
        o=g or next(i for i in range(1,p) if pow(i,n,p)==p-1)
        Q=144
        while Q<n*16+4:Q*=2
        cases.append({"n":n,"p":p,"omega":o,"Q":Q})
    save(files[0],cases)
    save(files[1],{
        "scope":"Postulated primitive cheaper residual construction at fixed w=1, x=p, F=8+e. No assertion of Fourier concentration, graph separation, shortestness, or optimal integral lifts; no quantum routine.",
        "input":"R=Z[X]/(X^n+1), P=(p,X-omega), e=(center_p(omega^-j))_j /p, U0=(8+X+X^-1)/12, Q=least 144*2^j>=16n+4, U=U0+1/Q, row (-UF,1+U), u=pF. Verify P domain via mod-p multiplication rank and an index-p basis. The P at n32 is nonprincipal by the cited class certificate.",
        "image":"Compute an actual fractional column HNF H for the row multiplication matrix Rm and verify both inclusions including an integral right inverse of H^-1 Rm; exhibit the ring Bezout identity and an explicit row lift for u/Q. Form the primitive v by dividing its H coordinates by their gcd.",
        "plane":"In H coordinates take the saturated integer double kernel of [v,zeta v], verify rank and gcd of all maximal minors=1. Extend v to a basis using gcdext and center the complement along v by rounding ties upward in the projected scalar product. Check norm bound and actual ambient primitivity.",
        "points":"Every j=0,...,Q-3. Find an actual integral two-track lift via HNF; check H coordinates primitive and outside QJ, and exact projected energy below that of u. Check u inside QJ. Compute the exact degree-n field-norm polynomial using the characteristic polynomial of -b/v, evaluate at every j, and cross-check first, middle and last by independent resultants. Record all point costs and field norms; more than one distinct norm implies distinct principal ideals. At least 16 are required.",
        "budget":"Two serial independent GP 2.17 processes; 60 wall seconds per case from process launch, 256M stack; no retries or tuning. Keep complete lines on timeout, with unfinished work identified explicitly.",
    })
    gp=Path(shutil.which("gp")).resolve()
    sources=[HERE/"run.py",HERE/"gate.gp",files[0],files[1]]
    save(files[2],{"files":{p.name:sha(p)for p in sources},"gp":str(gp),"gp_sha256":sha(gp)})


def run():
    mf=HERE/"manifest.json";target=HERE/"results.json";ledger=HERE/"points.jsonl"
    if target.exists() or ledger.exists():raise FileExistsError("Previous run")
    m=json.loads(mf.read_text())
    for f,h in m["files"].items():assert sha(HERE/f)==h
    gp=m["gp"];assert sha(Path(gp))==m["gp_sha256"]
    cases=json.loads((HERE/"cases.json").read_text());records=[]
    with ledger.open('x') as f:
        for case in cases:
            started=perf_counter()
            proc=subprocess.Popen([gp,"-q","-f","-s","256M",str(HERE/"gate.gp")],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            command="checkcase({n},{p},{omega},{Q});\n".format(**case)
            try:
                out,err=proc.communicate(command.encode(),timeout=max(.001,60-(perf_counter()-started)))
                status="error" if proc.returncode or err.strip() else "ok"
            except subprocess.TimeoutExpired:
                proc.kill();out,err=proc.communicate();status="timeout"
            rec={**case,"status":status,"wall_seconds":perf_counter()-started,"stderr":err.decode(errors="replace"),"points_received":0,"failed_point_checks":0}
            for line in out.splitlines(keepends=True):
                if not line.endswith(b'\n'):continue
                kind,*v=json.loads(line)
                if kind=="setup":
                    fields="n p omega Q common_row_denominator image_basis_determinant gcd_of_u_over_Q initial_plane_index saturated_plane_index projected_q_u projected_q_v projected_q_b center_shift primitive_J_coordinates complementary_J_coordinates v_field b_field".split()
                    rec["setup"]=dict(zip(fields,v,strict=True))
                elif kind=="point":
                    j,ok,cost,norm=v;rec["points_received"]+=1;rec["failed_point_checks"]+=1-int(ok)
                    f.write(json.dumps([case["n"],j,ok,cost,norm],separators=(",",":"))+"\n")
                elif kind=="end":
                    fields="accepted_or_tested_points failed_points distinct_exact_field_norms independent_resultants largest_cost_over_cost_u theoretical_distinct_norm_lower_bound".split()
                    rec["summary"]=dict(zip(fields,v,strict=True))
                else:raise ValueError(kind)
            if status=="ok":
                assert rec["points_received"]==case["Q"]-2 and "summary" in rec and not rec["failed_point_checks"]
            rec["uncompleted_points"]=case["Q"]-2-rec["points_received"]
            records.append(rec)
            print(case["n"],status,rec["points_received"],rec.get("summary",{}).get("distinct_exact_field_norms"),flush=True)
    save(target,{"manifest_sha256":sha(mf),"points_sha256":sha(ledger),"cases":records})


if __name__=="__main__":{"freeze":freeze,"run":run}[sys.argv[1]]()
