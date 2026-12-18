"""Independently verify the original chart, antipodal partition and durable slice coverage."""
from hashlib import sha256
from math import exp,isqrt,lgamma,log,pi
import json
from pathlib import Path
import sys
from time import monotonic,process_time

from flint import fmpz_mat
from reference import Geometry,ORDER

HERE=Path(__file__).resolve().parent
A=HERE.parent
ROOT=next(p for p in HERE.parents if (p/"hooiwagen-benchmarks").is_dir())
DARM=ROOT/"hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt"
SUB=DARM/"submissions"
sys.path[:0]=[str(DARM),str(SUB)]
from verification import Basis,parse_vector,vector_text,wire_bytes
from public_forms import lower_form,verify_small_search_range


def digest(raw):
    return sha256(raw).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def encode(value):
    return (json.dumps(value,sort_keys=True,separators=(",",":"))+"\n").encode()


def wirepath(value):
    return b"-1\n" if value is None else (" ".join(map(str,(len(value),*value)))+"\n").encode()


def cursor(row):
    n,*z=map(int,row)
    if n==-1:
        assert not z
        return None
    assert n==len(z)
    return tuple(z)


def legal_children(g,p):
    if len(p)==g.n:
        return ()
    remaining,signed=g.state(p)
    i,offset,nearest=g.center(p)
    r=isqrt(remaining//g.weights[i])
    low=-((r+offset)//g.scale)
    high=(r-offset)//g.scale
    if not signed:
        assert nearest==0 and offset==0
        low=0
    if not low<=nearest<=high:
        return ()
    return tuple(p+(x,) for x in (*range(nearest,high+1),*range(nearest-1,low-1,-1)))


def successor_after_tree(g,p):
    while p:
        parent=p[:-1]
        child_list=legal_children(g,parent)
        index=child_list.index(p)
        if index+1<len(child_list):
            return child_list[index+1]
        p=parent
    return None


def load_verified_chart():
    P=read(HERE/"plan.json")
    original=Basis.read(wire_bytes(HERE/"original.hnf.gz"))
    assert [original.rank,original.index,original.seed]==P["fixture"] and original.sha==P["hnf_sha"]
    frame=(HERE/"basis.txt").read_bytes()
    assert digest(frame)==P["basis_sha"]
    base=HERE/"B52-terminal.basis"
    order=next(s for s in read(HERE/"frame-prices.json")["verified"] if s["ordered_sha"]==P["basis_sha"])
    assert order["phase"]==0 and order["source"]=="B52-terminal"
    producer=read(HERE/"acquisition.json")
    assert producer["basis_source"]=="cold HNF" and producer["input_sha256"]==original.sha
    width52=next(r for r in producer["halls"]["svp"]["stages"] if r["width"]==52)
    assert digest(base.read_bytes())==width52["terminal_basis_sha256"] and width52["status"]==0
    all_rows=base.read_bytes().splitlines(keepends=True)
    assert sorted(order["permutation"])==list(range(original.rank))
    assert b"".join(all_rows[i] for i in order["permutation"])==frame
    rows=[list(map(int,r.split())) for r in frame.splitlines()]
    B=fmpz_mat(rows)
    assert abs(B.det())==original.column[0]
    for row in rows:
        original.verify(row)
    G=B*B.transpose()
    S,W,T=lower_form(G)
    verify_small_search_range(P["original_cap"],S,W,T)
    g=Geometry(S,P["original_cap"],tuple(W),tuple(tuple(row[i:]) for i,row in enumerate(T)))
    assert g.digest()==P["geometry_sha"]
    assert g.wire(P["per_slice_max_visits"])==(HERE/"worker-input.txt").read_bytes()
    E=fmpz_mat(T)
    diag_form=fmpz_mat([[e*w for e in row] for row,w in zip(T,W,strict=True)])
    positive=S*S*G-E.transpose()*diag_form
    # Independent positivity check via signs of characteristic-polynomial coefficients.
    coefficients=list(positive.charpoly())
    assert all((-1)**(original.rank-i)*a>0 for i,a in enumerate(coefficients))
    pending=parse_vector((HERE/"pending.txt").read_text())
    assert original.verify(pending,g.cap)[1]==P["known_input_hnf_t0"]
    assert digest((HERE/"acquisition.json").read_bytes())==P["acquisition_sha"]
    assert digest((HERE/"closed_ball_resumable.cpp").read_bytes())==P["source_sha"]
    assert digest((HERE/"ordinary-20b.json").read_bytes())==P["historical_20b_sha"]
    assert P["historical_credit"]==0
    return P,original,B,g


def check_partition(g,plan):
    file=HERE/"frontier.json"
    assert digest(file.read_bytes())==plan["frontier_sha"]
    design=read(file)
    expected=()
    for atom in design["atoms"]:
        at=tuple(atom["cursor"])
        assert at==expected
        assert g.state(at)==(atom["remaining"],atom["signed"])
        if atom["kind"]=="single-node":
            children=legal_children(g,at)
            expected=children[0] if children else successor_after_tree(g,at)
        else:
            assert atom["kind"]=="subtree"
            expected=successor_after_tree(g,at)
    assert expected is None
    assert design["shards"]==plan["shards"]
    last=()
    arm_last=0
    for s in plan["shards"]:
        a,b=s["atom_ordinals"]
        assert a==arm_last and b>a
        assert last==tuple(s["begin"])==tuple(design["atoms"][a]["cursor"])
        last=None if s["end"] is None else tuple(s["end"])
        if b<len(design["atoms"]):
            assert last==tuple(design["atoms"][b]["cursor"])
        else:
            assert last is None
        arm_last=b
    assert last is None and arm_last==len(design["atoms"])
    return design


def verify_slice(folder,lane,B,original,g,point,end,binary_sha,expected_ordinal):
    f=read(folder/"receipt.json")
    assert (f["lane"],f["slice"],f["geometry_sha"],f["worker_sha"])==(lane,expected_ordinal,g.digest(),binary_sha)
    assert f["design_plan_sha"]==digest((HERE/"plan.json").read_bytes())
    archive=f["artifacts"]
    assert set(archive)=={"descriptor.txt","cursor.txt","kernel.stdout","kernel.stderr"}
    for name,sha0 in archive.items():
        assert digest((folder/name).read_bytes())==sha0
    quota=f["visit_quota"]
    assert (folder/"descriptor.txt").read_bytes()==g.wire(quota)
    assert (folder/"cursor.txt").read_bytes()==wirepath(point)+wirepath(end)
    receipt={k:v for k,*v in [row.split() for row in (folder/"kernel.stderr").read_bytes().splitlines()]}
    assert len(receipt)==12 and receipt[b"order"]==[ORDER.encode()] and receipt[b"closed-ball-slice"]==[b"1"]
    assert cursor(receipt[b"begin"])==point and cursor(receipt[b"requested_end"])==end
    right=cursor(receipt[b"next"])
    if right is None:
        assert f["next"] is None
    else:
        assert list(right)==f["next"]
    status=receipt[b"status"][0].decode()
    assert f["status"]==status
    counts={k:int(receipt[k.encode()][0]) for k in ("nodes","leaves","resume_ancestors","setup_cpu_ns","validation_cpu_ns","walk_cpu_ns")}
    assert counts==f["counts"] and 0<counts["nodes"]<=quota
    assert g.key(point)<g.key(right)<=g.key(end)
    assert (status=="end" and right==end) or (status=="guard" and g.key(right)<g.key(end) and counts["nodes"]==quota)
    if point:
        assert counts["resume_ancestors"]==len(point)
    else:
        assert counts["resume_ancestors"]==0
    proof=[]
    zero=0
    previous=None
    lines=(folder/"kernel.stdout").read_bytes().splitlines()
    assert len(lines)==counts["leaves"]
    for line in lines:
        z=tuple(map(int,line.split()))
        assert len(z)==g.n
        tail=z[::-1]
        key=g.key(tail)
        assert g.key(point)<=key<g.key(right) and (previous is None or previous<key)
        remaining,_=g.state(tail)
        lower=sum(w*sum(a*c for a,c in zip(row,z[i:],strict=True))**2
                  for i,(w,row) in enumerate(zip(g.weights,g.upper,strict=True)))
        assert g.budget-lower==remaining and remaining>=0
        word=[int(v) for v in (fmpz_mat([list(z)])*B).tolist()[0]]
        if not any(z):
            assert not any(word) and lower==0 and lane==0
            zero+=1
            previous=key
            continue
        q,t0=original.verify(word)
        assert lower<=q*g.scale**2
        first_coordinate=sum(v*w for v,w in zip(original.column[1:],word[1:],strict=True))+original.column[0]*t0
        assert first_coordinate==word[0]
        proof.append(dict(q=q,t0=t0,word=word,coefficient=list(z),sha256=digest(vector_text(word).encode())))
        assert original.verify([-v for v in word],q)[1]==-t0
        previous=key
    assert proof==f["exact_physical_readbacks"]
    return right,dict(lane=lane,slice=expected_ordinal,begin=point,next=right,status=status,counts=counts,
                      external_wall_s=f["external_wall_s"],child_cpu_s=f["child_cpu_s"],physical_readbacks=proof,
                      zero_count=zero,manifest_sha=digest((folder/"receipt.json").read_bytes()))


def subtree_price(g,node):
    remaining,signed=g.state(node)
    kmax=g.n-len(node)
    if not remaining or not kmax:
        return 1.
    run=0.
    v=0.
    for d in range(1,kmax+1):
        run+=log(g.weights[kmax-d])
        v+=exp(d/2*log(pi*remaining/g.scale**2)-lgamma(d/2+1)-run/2)
    return 1.+(1. if signed else .5)*v


def interval_price(g,atoms,left,right):
    if g.key(left)==g.key(right):
        return 0.
    l,r=g.key(left),g.key(right)
    budget=0.
    def walk(at):
        key=g.key(at)
        stop=g.key(successor_after_tree(g,at))
        if stop<=l or key>=r:
            return 0.
        if l<=key and stop<=r:
            return subtree_price(g,at)
        return int(l<=key<r)+sum(walk(child) for child in legal_children(g,at))
    for atom in atoms:
        at=tuple(atom["cursor"])
        if atom["kind"]=="single-node":
            budget+=int(l<=g.key(at)<r)
        else:
            budget+=walk(at)
    return budget


def main():
    t,w=process_time(),monotonic()
    plan,original,B,g=load_verified_chart()
    design=check_partition(g,plan)
    folder=HERE/"archive"
    binary_sha=(folder/"closed-ball.sha256").read_text().split()[0]
    report=[]
    signed=[]
    reached=[]
    for item in plan["shards"]:
        lane=item["lane"]
        point=tuple(item["begin"])
        end=None if item["end"] is None else tuple(item["end"])
        D=folder/f"lane-{lane}"
        tapes=[]
        for j,path in enumerate(sorted(D.glob("slice-*"))):
            assert path.name==f"slice-{j:03d}"
            point,slice_result=verify_slice(path,lane,B,original,g,point,end,binary_sha,j)
            assert all(s["status"]!="end" for s in tapes)
            tapes.append(slice_result)
            for obj in slice_result["physical_readbacks"]:
                z=tuple(reversed(obj["coefficient"]))
                assert z not in reached
                reached.append(z)
                if obj["q"]<=g.cap:
                    sign=dict(obj,lane=lane,slice=j,receipt_sha=slice_result["manifest_sha"])
                    signed.extend((sign,dict(sign,word=[-x for x in obj["word"]],t0=-obj["t0"],
                                  coefficient=[-x for x in obj["coefficient"]],
                                  sha256=digest(vector_text([-x for x in obj["word"]]).encode()))))
        lane_actual=sum(r["counts"]["nodes"] for r in tapes)
        lane_cpu=sum(r["child_cpu_s"] for r in tapes)
        if (D/"status.json").is_file():
            terminal=read(D/"status.json")
            assert terminal["closed"]==(point==end)
            assert terminal["verified_visits"]==lane_actual and terminal["immutable_slice_count"]==len(tapes)
            assert terminal["next"]==(None if point is None else list(point))
        else:
            terminal=None
        theory=interval_price(g,design["atoms"],point,end)
        report.append(dict(lane=lane,begin=item["begin"],end=end,next=point,closed=point==end,
                           nodes=lane_actual,cpu=lane_cpu,wall=sum(r["external_wall_s"] for r in tapes),
                           zero_count=sum(r["zero_count"] for r in tapes),
                           actual_visits_per_cpu_s=lane_actual/lane_cpu if lane_cpu else None,
                           actual_slice_distribution=[r["counts"]["nodes"] for r in tapes],
                           selected_range_volume_estimate=item["sum_continuous_estimated_visits"],
                           remaining_interval_volume_estimate=theory,slices=tapes,terminal=terminal))
    all_closed=all(x["closed"] for x in report)
    zero=sum(x["zero_count"] for x in report)
    count=sum(x["nodes"] for x in report)
    assert zero<=1
    if all_closed:
        assert zero==1 and signed and min(x["q"] for x in signed)<=g.cap
    proof=dict(fixture=plan["fixture"],hnf_sha=original.sha,geometry_sha=g.digest(),source_sha=plan["source_sha"],
               binary_sha=binary_sha,ordinary_descriptor_sha=digest((HERE/"worker-input.txt").read_bytes()),
               lower_form_positive=True,complete_closed_original_ball=all_closed,partition_checked=True,
               nonzero_returned_signed=sorted(signed,key=lambda x:(x["q"],x["word"])),zero=zero,visits=count,
               squared_minimum=min(x["q"] for x in signed) if all_closed else None,
               valid_complete_original_range_boundary_count=len(report),
               distinct_native_nonzero_leaves_len=len(reached),lanes=report,
               compilation=(folder/"compile.time").read_text().strip(),
               supervisor=read(folder/"supervisor-clocks.json") if (folder/"supervisor-clocks.json").is_file() else None,
               first_round=read(HERE/"round1/independent-readback.json") if (HERE/"round1/independent-readback.json").is_file() else None,
               verification_cpu=process_time()-t,verification_wall=monotonic()-w)
    (HERE/"independent-readback.json").write_text(json.dumps(proof,indent=2)+"\n")
    print(json.dumps({"visits":count,"complete":all_closed,"best_signed":min((x["q"] for x in signed),default=None),
                      "lanes":[dict(lane=x["lane"],visits=x["nodes"],closed=x["closed"],next=x["next"],
                                remaining_proxy=round(x["remaining_interval_volume_estimate"])) for x in report]}))


if __name__=="__main__":
    main()
