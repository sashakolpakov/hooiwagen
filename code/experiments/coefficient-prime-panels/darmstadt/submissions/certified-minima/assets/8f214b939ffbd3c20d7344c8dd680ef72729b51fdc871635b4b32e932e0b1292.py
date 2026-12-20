"""Independently replay a pinned original-HNF cursor without a native rerun."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic, process_time

from flint import fmpz_mat


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DARMSTADT = ROOT/"hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt"
sys.path[:0] = [str(HERE.parent/"closed-ball-resume-design"),str(DARMSTADT),str(DARMSTADT/"submissions")]
from reference import Geometry, ORDER
from public_forms import lower_form, verify_small_search_range
from verification import Basis, parse_vector, vector_text


def digest(wire):
    return sha256(wire).hexdigest()


def verify_hash_list(folder,name):
    known={}
    for line in (folder/name).read_text().splitlines():
        digest0, member=line.split()
        assert Path(member).name==member and member not in known
        raw=(folder/member).read_bytes()
        assert digest(raw)==digest0,(member,digest0)
        known[member]=digest0
    return known


def parse_cursor(raw):
    depth,*coord=map(int,raw)
    if depth==-1:
        assert not coord
        return None
    assert len(coord)==depth
    return tuple(coord)


def verify(folder, output):
    t,w=process_time(),monotonic()
    approved=verify_hash_list(folder,"INPUT-SHA256SUMS")
    terminal=verify_hash_list(folder,"terminal-SHA256SUMS")
    assert (folder/"native.exit").read_text().strip()=="0"
    pre=json.loads((folder/"preflight.json").read_bytes())
    for name, key in (("basis.txt", "basis_sha256"), ("closed_ball_resumable.cpp", "native_source_sha256"),
                      ("worker-input.txt", "descriptor_sha256"), ("cursor.txt", "cursor_sha256"),
                      ("paid-result.json", "source_receipt_sha256"), ("witness.txt", "witness_sha256")):
        assert approved[name] == pre[key]
    witness = parse_vector((folder / "witness.txt").read_text())
    acquired = json.loads((folder / "paid-result.json").read_bytes())
    assert acquired["basis_source"]=="cold HNF" and acquired["support"]==pre["fixture"][0]
    assert acquired["input_sha256"]==pre["hnf_sha256"]
    assert acquired["organizer_svp_q_max"]==pre["organizer_svp_q_max"] < pre["cap"]
    matches=[item for hall in acquired["halls"].values() for item in hall.values()
             if isinstance(item,dict) and item.get("word") in (witness,[-x for x in witness])]
    assert matches and all(item["q"]==pre["cap"] for item in matches)
    basis=Basis.read((folder/"literal.hnf").read_bytes())
    assert basis.sha==pre["hnf_sha256"] and [basis.rank,basis.index,basis.seed]==pre["fixture"]
    n,scale,cap,limit=map(int,(folder/"worker-input.txt").read_bytes().splitlines()[0].split())
    assert (n,cap,limit)==(basis.rank,pre["cap"],pre["visit_limit"])
    assert basis.verify(witness)==(cap,pre["witness_t0"])
    _,w0,*tri0=[tuple(map(int,l.split())) for l in (folder/"worker-input.txt").read_bytes().splitlines()]
    g=Geometry(scale,cap,w0,tuple(tri0))
    assert g.digest()==pre["geometry_sha256"] and g.wire(limit)==(folder/"worker-input.txt").read_bytes()
    rows=[list(map(int,l.split())) for l in (folder/"basis.txt").read_bytes().splitlines()]
    assert len(rows)==n and all(len(row)==n for row in rows)
    matrix=fmpz_mat(rows)
    assert abs(matrix.det())==basis.column[0]
    for row in rows: basis.verify(row)

    real_gram=matrix*matrix.transpose()
    s,w1,tri1=lower_form(real_gram)
    assert scale==s and list(w0)==w1 and list(tri0)==[tuple(row[i:]) for i,row in enumerate(tri1)]
    verify_small_search_range(cap,scale,w1,tri1)
    L=fmpz_mat(tri1)
    D=fmpz_mat([[v*w for v in row] for row,w in zip(tri1,w1)])
    residual=scale**2*real_gram-L.transpose()*D
    perm,left,dia,right=residual.fflu()
    assert perm.is_one() and left.transpose()==right
    assert all(left[i,i]>0 and dia[i,i]==left[i,i]*(left[i-1,i-1] if i else 1) for i in range(n))

    assert (folder/"cursor.txt").read_text()=="0\n-1\n"
    keys=("closed-ball-slice","order","begin","requested_end","next","status",
          "nodes","leaves","resume_ancestors","setup_cpu_ns","validation_cpu_ns","walk_cpu_ns")
    lines=[s.split() for s in (folder/"kernel.stderr").read_text().splitlines()]
    assert tuple(a[0] for a in lines)==keys
    fields={k:v for k,*v in lines}
    assert fields["closed-ball-slice"]==["1"] and fields["order"]==[ORDER]
    assert parse_cursor(fields["begin"])==() and parse_cursor(fields["requested_end"]) is None
    next_cursor=parse_cursor(fields["next"])
    mode,=fields["status"]
    assert mode in ("end","guard") and (mode=="end")== (next_cursor is None)
    counts={k:int(fields[k][0]) for k in keys[6:]}
    assert all(len(fields[k])==1 and counts[k]>=0 for k in keys[6:])
    assert 0<counts["nodes"]<=limit and counts["resume_ancestors"]==0
    if mode=="guard":
        assert counts["nodes"]==limit
        g.state(next_cursor)
    else:
        assert mode=="end" and next_cursor is None
    leaf_count=zero=0
    previous=()
    edge=g.key(next_cursor)
    raw_grades=[]
    valid=[]
    extra=Counter()
    for l in (folder/"kernel.stdout").read_bytes().splitlines():
        z=tuple(map(int,l.split()))
        assert len(z)==n and next((x for x in reversed(z) if x),0)>=0
        path=z[::-1]
        leaf_key=g.key(path)
        assert previous<leaf_key<edge
        previous=leaf_key
        # This check recomputes the native form directly in column order.
        low=sum(w*sum(a*x for a,x in zip(row,z[i:]))**2
                for i,(w,row) in enumerate(zip(g.weights,g.upper)))
        assert low<=g.budget and g.state(path)[0]==g.budget-low
        v=list(map(int,(fmpz_mat([list(z)])*matrix).tolist()[0]))
        leaf_count+=1
        if not any(v):
            zero+=1
            assert not any(z)
            raw_grades.append(dict(coefficient=z,lower_form_numerator=low,physical_q=0))
            continue
        q,t0=basis.verify(v)
        assert t0*basis.column[0]+sum(c*x for c,x in zip(basis.column[1:],v[1:]))==v[0]
        assert low<=q*scale**2
        raw_grades.append(dict(coefficient=z,lower_form_numerator=low,physical_q=q,first_hnf=t0))
        sign_change=[-x for x in v]
        assert basis.verify(sign_change,q)==(q,-t0)
        if q>cap:
            extra[str(q)]+=2
            continue
        for word,t0 in [(v,t0),(sign_change,-t0)]:
            valid.append(dict(word=word,q=q,t0=t0,sha256=digest(vector_text(word).encode())))
    assert leaf_count==counts["leaves"] and zero==1
    assert len({tuple(rec["word"]) for rec in valid})==len(valid)
    valid.sort(key=lambda r:(r["q"],r["word"]))
    cpu_wall,user,sys_time,exit_status=(folder/"native-clock.txt").read_text().splitlines()[-1].split()
    assert int(exit_status)==0
    cpu=float(user)+float(sys_time)
    complete=mode=="end"
    if complete:
        assert any(row["word"] == witness for row in valid)
    report=dict(format="hooiwagen.closed-ball-slice-independent-readback.v1",
                fixture=[basis.rank,basis.index,basis.seed],hnf_sha256=basis.sha,
                source_acquisition_receipt_sha256=pre["source_receipt_sha256"],
                verified_full_original_basis_sha256=pre["basis_sha256"],verified_determinant_equals_hnf=True,
                all_basis_rows_original_hnf_verified=n,exact_lower_form_positive=True,
                geometry_sha256=pre["geometry_sha256"],native_source_sha256=pre["native_source_sha256"],
                descriptor_sha256=pre["descriptor_sha256"],cap=cap,visit_limit=limit,
                order=ORDER,begin=[],requested_end=None,next_cursor=next_cursor,status=mode,
                complete_closed_original_ball=complete,native_counts=counts,
                exact_raw_leaves=raw_grades,zero_leaf_count=zero,signed_words=valid,
                out_of_cap_signed_grades=extra,shorter_than_input_witness=sum(r["q"]<cap for r in valid),
                squared_minimum=valid[0]["q"] if complete else None,
                native_cpu=cpu,native_wall=float(cpu_wall),
                terminal_hashes=terminal,approved_input_hashes=approved,
                independent_cpu=process_time()-t,independent_wall=monotonic()-w)
    output.write_text(json.dumps(report,indent=2)+"\n")
    print("closed",complete,"nodes",counts["nodes"],"minimum",report["squared_minimum"],
          "verified signs",len(valid),"shorter",report["shorter_than_input_witness"],
          "verified leaf grades",[r["physical_q"] for r in raw_grades],flush=True)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("capture",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    verify(args.capture,args.output)
