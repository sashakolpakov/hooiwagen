"""Check the frozen gate, then complete its fixed literal affine integer slices."""
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import monotonic,process_time

from flint import fmpz_mat
from reference import Geometry,ORDER

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/"signed-block-phase-validation/submissions"))
from verification import Basis,wire_bytes


def read(path):
    return json.loads(path.read_bytes())


def digest(data):
    return sha256(data).hexdigest()


def save(path,data):
    path.write_text(json.dumps(data,sort_keys=True,separators=(",",":"))+"\n")


def cpu():
    child=resource.getrusage(resource.RUSAGE_CHILDREN)
    return process_time()+child.ru_utime+child.ru_stime


def parse(data):
    return [tuple(map(int,line.split())) for line in data.splitlines()]


def read_cursor(packet):
    d,*row=map(int,packet)
    if d==-1:
        assert not row
        return None
    assert d==len(row)
    return tuple(row)


def verify_geometry(A,g):
    m=g.n
    R=fmpz_mat([[0]*i+list(row) for i,row in enumerate(g.upper)])
    W=fmpz_mat([[int(x)*ww for x in row] for row,ww in zip(R.tolist(),g.weights,strict=True)])
    G=g.scale*g.scale*(A*A.transpose())-R.transpose()*W
    P,L,D,U=G.fflu()
    assert P.is_one() and L.transpose()==U
    assert all(L[i,i]>0 and D[i,i]==L[i,i]*(L[i-1,i-1] if i else 1) for i in range(m))


def main():
    assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(sys.argv)==2
    orig_path=Path(sys.argv[1]).resolve()/"original.hnf.gz"
    B=Basis.read(wire_bytes(orig_path))
    freeze=read(HERE/"plan.json")
    native_plan=read(HERE/"native-plan/plan.json")
    assert native_plan["native_launch_passed_gate"] and native_plan["selected_hall"]=="strict Approx-SVP"
    assert native_plan["hnf_sha"]==B.sha==freeze["hnf_sha"]
    screen=read(HERE/"projected-screen.json")
    assert digest((HERE/"projected-screen.json").read_bytes())==native_plan["projected_screen_sha"]
    assert screen["all_filter_survivors_exactly_checked"]
    head_data=(HERE/"head.basis").read_bytes()
    assert digest(head_data)==native_plan["head_sha"]==screen["head_sha"]
    assert sum(j["native_visits_upper"] for j in native_plan["jobs"])<=freeze["certified_total_native_visit_limit"]
    head=parse(head_data)
    assert len(head)==freeze["head_rank"]
    for row in head:
        B.verify(list(row))
    worker=HERE/"closed-ball"
    worker_sha=digest(worker.read_bytes())
    assert worker_sha==(HERE/"closed-ball.sha256").read_text().split()[0]
    out=HERE/"integral"
    out.mkdir(exist_ok=False)
    cpu0,wall0=cpu(),monotonic()
    horizon=wall0+native_plan["native_wall_guard"]
    receipts=[]
    best={}
    for job in native_plan["jobs"]:
        alias=job["file"]
        descriptor=(HERE/"native-plan"/(alias+".native")).read_bytes()
        raw_cursor=(HERE/"native-plan"/(alias+".cursor")).read_bytes()
        assert digest(descriptor)==job["descriptor_sha"] and digest(raw_cursor)==job["cursor_sha"]
        (n,s,cap,allowance),w,*t=parse(descriptor)
        assert cap==freeze["strict_displayed_approx_cap"] and allowance==job["native_visits_upper"]
        g=Geometry(s,cap,w,tuple(t))
        assert g.digest()==job["geometry_sha"]
        begin,end=[read_cursor(x) for x in parse(raw_cursor)]
        assert begin==tuple(job["begin"]) and end==(tuple(job["end"]) if job["end"] is not None else None)
        rows=head if job["zero_coset"] else [*head,tuple(job["raw_offset"]["word"])]
        matrix=fmpz_mat(rows)
        assert matrix.nrows()==n
        verify_geometry(matrix,g)
        folder=out/alias
        folder.mkdir()
        (folder/"descriptor.txt").write_bytes(descriptor)
        (folder/"cursor.txt").write_bytes(raw_cursor)
        called,t0=monotonic(),cpu()
        if called>=horizon:
            break
        with (folder/"native.stdout").open("wb") as a,(folder/"native.stderr").open("wb") as b:
            try:
                command=subprocess.run([str(worker),"--slice",str(folder/"cursor.txt")],input=descriptor,
                                       stdout=a,stderr=b,timeout=max(.1,horizon-monotonic()))
                code=command.returncode
            except subprocess.TimeoutExpired:
                code=None
        elapsed,used=monotonic()-called,cpu()-t0
        raw_out=(folder/"native.stdout").read_bytes()
        raw_err=(folder/"native.stderr").read_bytes()
        receipt=dict(id=alias,status=code,native_cpu=used,native_wall=elapsed,complete=False,
                     stdout_sha=digest(raw_out),stderr_sha=digest(raw_err),job=job)
        if code==0:
            fields={k:values for k,*values in (r.split() for r in raw_err.splitlines())}
            assert fields[b"order"]==[ORDER.encode()] and fields[b"closed-ball-slice"]==[b"1"]
            assert read_cursor(fields[b"begin"])==begin and read_cursor(fields[b"requested_end"])==end
            return_cursor=read_cursor(fields[b"next"])
            visits=int(fields[b"nodes"][0])
            assert 0<visits<=allowance
            terminal=fields[b"status"]==[b"end"] and return_cursor==end
            words=[]
            old=None
            zeros=0
            for z in parse(raw_out):
                path=g.key(z[::-1])
                assert g.key(begin)<=path<g.key(return_cursor) and (old is None or old<path)
                old=path
                assert job["zero_coset"] or z[-1]==1
                p=[sum(u*v for u,v in zip(z,col,strict=True)) for col in zip(*rows,strict=True)]
                if not any(p):
                    zeros+=1
                    assert job["zero_coset"] and not any(z)
                    continue
                q,k=B.verify(p)
                words.append(dict(coefficient=z,q=q,word=p,t0=k,through_cap=q<=cap))
                if q<=cap:
                    label="SVP" if q<=freeze["svp_cap"] else "Approx-SVP"
                    if label not in best or q<best[label]["q"]:
                        assert B.verify([-x for x in p],q)[1]==-k
                        best[label]=dict(words[-1],job=alias)
            assert len(words)+zeros==int(fields[b"leaves"][0])
            receipt.update(complete=terminal,visited_nodes=visits,leaves=len(words)+zeros,
                           literal_zero=zeros,all_nonzero_readbacks=words,next=return_cursor,
                           native_cpu_fields={k:int(fields[k.encode()][0]) for k in
                                    ("resume_ancestors","setup_cpu_ns","validation_cpu_ns","walk_cpu_ns")})
        receipts.append(receipt)
        save(folder/"receipt.json",receipt)
        print(json.dumps({k:receipt.get(k) for k in ("id","status","complete","native_cpu","native_wall",
                                                    "visited_nodes","leaves","literal_zero")}),flush=True)
        if not receipt["complete"]:
            break
    summary=dict(fixture=freeze["fixture"],hnf_sha=B.sha,worker_sha=worker_sha,complete_planned_scope=
                 len(receipts)==len(native_plan["jobs"]) and all(r["complete"] for r in receipts),
                 svp_scope=freeze["svp_cap"],approx_scope=freeze["strict_displayed_approx_cap"],
                 native_planned_sha=digest((HERE/"native-plan/plan.json").read_bytes()),receipts=receipts,
                 best=best,spent_cpu=cpu()-cpu0,spent_wall=monotonic()-wall0)
    save(out/"result.json",summary)
    print(json.dumps({k:v for k,v in summary.items() if k!="receipts"}))


if __name__=="__main__":
    main()
