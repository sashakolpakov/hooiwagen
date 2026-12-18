"""Stage independently verified rank-64 intervals, and separate Hall and minima records."""
from collections import Counter
import argparse
import csv
import gzip
import json
from hashlib import sha256
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from audit import HERE,SUB,read,encode
from certified_minima import export_certified_minima
from registry import normalize,entry_id
from verification import Basis,parse_vector,vector_text,wire_bytes


def sha(raw):
    return sha256(raw).hexdigest()


def seal(directory):
    entries=[p for p in sorted(directory.rglob("*")) if p.is_file() and p.name!="SHA256SUMS"]
    whole="".join(f"{sha(p.read_bytes())}  {p.relative_to(directory)}\n" for p in entries).encode()
    (directory/"SHA256SUMS").write_bytes(whole)
    return sha(whole)


def archival_files(lane=None):
    manifest=[HERE/f for f in ("prepare.py","run.py","audit.py","stage.py","launch.sh","reference.py",
                              "closed_ball_resumable.cpp","basis.txt","B52-terminal.basis","original.hnf.gz","acquisition.json",
                              "ordinary-20b.json","pending.txt","frame-prices.json","frontier.json","plan.json",
                              "worker-input.txt","INPUT-SHA256SUMS","independent-readback.json")]
    top=HERE/"archive"
    manifest.extend(f for f in sorted(top.iterdir()) if f.is_file())
    manifest.extend(HERE/name for name in ("prepare_resume.py","resume_guard.py","resume.sh","launch_resume.sh",
                                           "collect.sh","resume.json","RESUME-SHA256SUMS") if (HERE/name).is_file())
    for f in sorted(top.glob("lane-*")):
        if f.is_dir() and (lane is None or f.name==f"lane-{lane}"):
            manifest.extend(p for p in sorted(f.rglob("*")) if p.is_file())
    for summary in (HERE/"round1",top/"initial-round"):
        if summary.is_dir():
            manifest.extend(p for p in sorted(summary.iterdir()) if p.is_file())
    return manifest


def unique_event_rows(report):
    signed={}
    for row in report["nonzero_returned_signed"]:
        if row["q"]<HERE_CAP:
            key=min(tuple(row["word"]),tuple(-x for x in row["word"]))
            if key not in signed or tuple(row["word"])<tuple(signed[key]["word"]):
                signed[key]=row
    return sorted(signed.values(),key=lambda a:(a["q"],a["word"]))


def add_hall(report,original,max_grade):
    earlier=plan["original_cap"]
    root=HERE/"hall-intake"
    small=unique_event_rows(report)
    if not small:
        return
    evidence=root/"evidence"
    evidence.mkdir(parents=True,exist_ok=True)
    docs=[]
    reviews=[]
    for row in small:
        q,t0=original.verify(row["word"],row["q"])
        assert q<earlier and q<=max_grade and t0==row["t0"]
        lane_num,part=row["lane"],row["slice"]
        source_slice=HERE/"archive"/f"lane-{lane_num}"/f"slice-{part:03d}"
        proof_raw=encode(dict(fixture=plan["fixture"],original_hnf_sha=original.sha,
                              exact_full_basis_sha=plan["basis_sha"],geometry_sha=plan["geometry_sha"],
                              signed=row,verified_original_q=q,verified_first_hnf=t0,
                              verified_slice_receipt_sha=sha((source_slice/"receipt.json").read_bytes())))
        proof=sha(proof_raw)
        (evidence/(proof+".gz")).write_bytes(gzip.compress(proof_raw,mtime=0))
        note=(f"Hooiwagen exact signed rank64/160/4 acquisition from a checked antipodal cursor interval, "
              f"lane {lane_num}, squared q {q}. Organizer SVP admission maximum {max_grade}. "
              "The finite acquisition receipt and full certificate status are distinct.")
        evidence_body=dict(fixture=[64,160,4],signed=row,cursor_slice_receipt=read(source_slice/"receipt.json"),
                           original_proof_sha=proof,geometry_sha=plan["geometry_sha"],note=note)
        packet=encode(evidence_body)
        source_hash=sha(packet)
        name=root/f"word-result-{source_hash[:16]}.json"
        name.write_bytes(packet)
        (evidence/(source_hash+".gz")).write_bytes(gzip.compress(packet,mtime=0))
        for artifact in sorted(f for f in source_slice.iterdir() if f.is_file()):
            data=artifact.read_bytes()
            (evidence/(sha(data)+".gz")).write_bytes(gzip.compress(data,mtime=0))
        doc=dict(index=160,seed=4,hnf=str(HERE/"original.hnf.gz"),hnf_sha=original.sha,word=row["word"],
                 q=q,source=str(name),source_sha=source_hash,disposition="candidate",source_group="project",
                 review_hall="SVP",attribution="Hooiwagen",ideal_use="yes",
                 method="Hooiwagen exact antipodal cursor acquisition on independently verified original rank64 chart.",
                 note=note,form_note=note,link="https://github.com/sashakolpakov/hooiwagen")
        out,text,p=normalize(doc,root,{},{},{},SUB,{})
        assert int(out["first_coefficient"])==t0 and p["source_sha"]==source_hash and text==vector_text(row["word"])
        docs.append(doc)
        reviews.append([out["id"],source_hash,"hooiwagen_only",note,proof])
        (root/f"word-{q}-{row['sha256'][:8]}.txt").write_text(text)
    (root/"registry.jsonl").write_text("".join(json.dumps(r,separators=(",",":"))+"\n" for r in docs))
    (root/"acquisition-reviews.tsv").write_text("".join("\t".join(r)+"\n" for r in reviews))
    (root/"summary.json").write_bytes(encode(dict(qualifying=len(docs),q=[x["q"] for x in docs],complete=report["complete_closed_original_ball"])))
    print("hall",seal(root),[x["q"] for x in docs],flush=True)


def add_timings(report,original):
    out=HERE/"timing-intake"
    evidence=out/"evidence"
    evidence.mkdir(parents=True,exist_ok=False)
    rows=[]
    for lane in report["lanes"]:
        refs={}
        for p in archival_files(lane["lane"]):
            data=p.read_bytes()
            h=sha(data)
            (evidence/(h+".gz")).write_bytes(gzip.compress(data,mtime=0))
            refs[str(p.relative_to(HERE))]=h
        detail=dict(fixture=plan["fixture"],hnf_sha=original.sha,geometry_sha=plan["geometry_sha"],
                    scope="One bounded Ubuntu native interval of the verified four-lane antipodal chart. "
                          "Previous legacy continuation and common setup are separately charged.",
                    interval=lane,compiled=report["compilation"],complete_original=report["complete_closed_original_ball"],
                    supervisor=report["supervisor"],first_window_visit_total=(report["first_round"] or {}).get("visits"),
                    pinned_assets=refs)
        data=encode(detail)
        h=sha(data)
        (evidence/(h+".gz")).write_bytes(gzip.compress(data,mtime=0))
        grades=[x["q"] for r in lane["slices"] for x in r["physical_readbacks"] if x["q"]<=plan["original_cap"]]
        rows.append(["64-160-4",f"hooiwagen-stock-free/rank64-160-4-four-lane-cursor/lane{lane['lane']}",
             (f"Closed assigned interval; {lane['nodes']} visited nodes" if lane["closed"] else
              f"Verified resumable interval prefix; {lane['nodes']} visited nodes"),len(grades),
             lane["cpu"],detail["scope"],lane["wall"],min(grades,default=""),"",original.sha,
             f"../../evidence/{h}.gz",h])
    with (out/"hooiwagen-closed-ball.csv").open("w",newline="") as h:
        w=csv.writer(h,lineterminator="\n")
        w.writerow(["fixture","batch","status","returned_rows","case_cpu_s","clock_scope","case_wall_s",
                    "best_svp_band_q","best_approx_band_q","hnf_sha256","timing_member","timing_sha256"])
        w.writerows(rows)
    summary=dict(fixture=plan["fixture"],native_total=report["visits"],squared_minimum=report["squared_minimum"],
                 complete=report["complete_closed_original_ball"],lane_slices=[{k:v for k,v in lane.items()
                           if k not in ("slices",)} for lane in report["lanes"]])
    (out/"summary.json").write_bytes(encode(summary))
    print("timings",seal(out),report["visits"],flush=True)


def add_minimum(report,original):
    if not report["complete_closed_original_ball"]:
        return
    assert report["partition_checked"] and report["zero"]==1
    out=HERE/"minima-intake"
    assets=out/"assets"
    assets.mkdir(parents=True,exist_ok=False)
    evidence={}

    def source(path):
        data=path.read_bytes()
        signed=sha(data)
        names=assets/(signed+path.suffix)
        if not names.exists():
            names.write_bytes(data)
        evidence[signed]=dict(path=str(names.relative_to(out)),sha256=signed,origin_path=path.name)
        return signed

    q=report["squared_minimum"]
    words=sorted(r["word"] for r in report["nonzero_returned_signed"])
    shell=sorted(r["word"] for r in report["nonzero_returned_signed"] if r["q"]==q)
    assert shell and sorted([-v for v in w] for w in shell)==shell
    witness=shell[0]
    witness_sha=sha(vector_text(witness).encode())
    patch=dict(format="hooiwagen.archived-closed-ball.v1",complete=True,
               hnf_sha=original.sha,rank=64,index=160,seed=4,cap=plan["original_cap"],squared_minimum=q,
               signed_shortest=len(shell),signed_count=len(words),words=words,
               grade_counts=dict(Counter(str(r["q"]) for r in report["nonzero_returned_signed"])),
               archived_result=dict(input_sha256=original.sha,rank=64,cap=plan["original_cap"],
                   squared_minimum=q,nodes=report["visits"],complete=True,status="end",begin=[],next_cursor=None,
                   exact_readback_sha256=sha((HERE/"independent-readback.json").read_bytes())))
    payload=HERE/"archived-proof.json"
    payload.write_bytes(encode(patch))
    literal=HERE/"literal.hnf"
    assert literal.read_bytes()==wire_bytes(HERE/"original.hnf.gz")
    hnf=source(literal)
    assert hnf==original.sha
    witness_sign_record=next(r for r in report["nonzero_returned_signed"] if r["word"]==witness)
    earlier=parse_vector((HERE/"pending.txt").read_text())
    earlier_q,earlier_t0=original.verify(earlier,HERE_CAP)
    saved_provenance=dict(fixture=plan["fixture"],hnf_sha=original.sha,
         before_search=dict(word=earlier,q=earlier_q,t0=earlier_t0,witness_source_sha=sha((HERE/"pending.txt").read_bytes()),
                            acquisition_sha=plan["acquisition_sha"],full_chart_b52_dual_order_sha=plan["basis_sha"],
                            known_antipodal_cursor=plan["known_input_antipodal_cursor"]),
         certified_witness=dict(word=witness,q=q,t0=original.verify(witness)[1],lane=witness_sign_record["lane"],
                            slice=witness_sign_record["slice"],cursor_receipt_sha=witness_sign_record["receipt_sha"],
                            literal_hnf_coordinates=[original.verify(witness)[1],*witness[1:]],
                            is_antipodal_equivalent_to_prior=witness in (earlier,[-v for v in earlier])),
         exact_cursor_cover=[dict(lane=s["lane"],begin=s["begin"],end=s["end"],closed=s["closed"],nodes=s["nodes"],
                                  committed_boundary_receipts=[r["manifest_sha"] for r in s["slices"]]) for s in report["lanes"]],
         timing=dict(first_supervisor_wall=report["first_round"]["supervisor"]["elapsed"],
                     second_supervisor_wall=report["supervisor"]["elapsed"],
                     combined_supervisor_wall=report["first_round"]["supervisor"]["elapsed"]+report["supervisor"]["elapsed"],
                     summed_native_process_cpu=sum(s["cpu"] for s in report["lanes"]),
                     summed_native_process_wall=sum(s["wall"] for s in report["lanes"]),
                     shared_compilation=report["compilation"],
                     complete_independent_verification_cpu=report["verification_cpu"],
                     arithmetic_chart_pricing_cpu=plan["arithmetic_cpu"],
                     reused_cold_stock_free_acquisition=read(HERE/"acquisition.json")["total_cpu"],
                     reused_cold_stock_free_acquisition_wall=read(HERE/"acquisition.json")["total_wall"],
                     earlier_unsharded_certification_visit_credit=plan["historical_credit"]))
    witness_evidence=HERE/"witness-provenance.json"
    witness_evidence.write_bytes(encode(saved_provenance))
    claims=[source(p) for p in (payload,witness_evidence,*archival_files())]
    doc=dict(domain="full_original_hnf",hnf_sha=original.sha,hnf_source=hnf,index=160,seed=4,rank=64,
             minimum_q=q,producer="Hooiwagen disjoint antipodal exact lower-form cursor traversal and literal original replay",
             proof_kind="archived_closed_ball",proof_scope="complete_signed_first_shell",
             proof_sources=[dict(id=h,selector=[]) for h in claims],proved_through_cap=plan["original_cap"],
             signed_shell=shell,signed_shell_count=len(shell),
             signed_shell_sha256=sha(encode(shell).rstrip(b"\n")),witness=witness,
             witness_entry_id=entry_id(original.sha,witness_sha),witness_sha=witness_sha,
             witness_hnf_t0=original.verify(witness)[1],
             witness_provenance="Verified original signed first from complete, disjoint Hooiwagen cursor intervals.")
    (out/"minima.jsonl").write_bytes(encode(doc))
    (out/"sources.json").write_text(json.dumps(evidence,indent=2,sort_keys=True)+"\n")
    h=seal(out)
    with TemporaryDirectory(prefix="hooiwagen-64-shards-minima-") as tmp:
        dest=Path(tmp)/"dry.sqlite3"
        verified=export_certified_minima(SUB,out,dest)
        with sqlite3.connect(f"file:{dest}?mode=ro",uri=True) as sql:
            result=sql.execute("select rank,conductor,seed,minimum_q,signed_shell_count from minima").fetchone()
            assert result==(64,160,4,str(q),len(shell))
            assert sql.execute("pragma integrity_check").fetchone()==("ok",)
            assert not sql.execute("pragma foreign_key_check").fetchall()
    print("minima",h,verified,flush=True)


plan=read(HERE/"plan.json")
HERE_CAP=plan["original_cap"]


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--hall-only",action="store_true")
    args=cli.parse_args()
    original=Basis.read(wire_bytes(HERE/"original.hnf.gz"))
    report=read(HERE/"independent-readback.json")
    assert report["hnf_sha"]==plan["hnf_sha"]==original.sha
    assert original.verify(parse_vector((HERE/"pending.txt").read_text()),HERE_CAP)[0]==HERE_CAP
    add_hall(report,original,plan["svp_cutoff"])
    if not args.hall_only:
        assert report["supervisor"] is not None
        add_timings(report,original)
        add_minimum(report,original)


if __name__=="__main__":
    main()
