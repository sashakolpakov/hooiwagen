"""Run four disjoint antipodal cursor intervals with durable bounded receipts."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import socket
import subprocess
import sys
from time import monotonic,time

HERE=Path(__file__).resolve().parent
ROOT=next((p for p in HERE.parents if (p/"hooiwagen-benchmarks").is_dir()),None)
SUB=(ROOT/"hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt/submissions"
     if ROOT else HERE.parent/"signed-block-phase-validation/submissions")
sys.path.insert(0,str(SUB))
from verification import Basis,wire_bytes,vector_text
from reference import Geometry,ORDER


def digest(raw):
    return sha256(raw).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def encode(value):
    return (json.dumps(value,sort_keys=True,separators=(",",":"))+"\n").encode()


def committed(path,raw):
    tmp=path.with_name(path.name+".tmp")
    with tmp.open("wb") as f:
        f.write(raw)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)
    fd=os.open(path.parent,os.O_DIRECTORY|os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def ns_child():
    r=resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime+r.ru_stime


def geometry():
    doc=(HERE/"worker-input.txt").read_bytes()
    (n,scale,cap,quota),w,*upper=[tuple(map(int,r.split())) for r in doc.splitlines()]
    G=Geometry(scale,cap,w,tuple(upper))
    assert (G.n,len(w))==(n,n) and doc==G.wire(quota)
    return G


def path_format(cursor):
    return "-1\n" if cursor is None else " ".join(map(str,(len(cursor),*cursor)))+"\n"


def cursor(fields):
    depth,*z=map(int,fields)
    if depth==-1:
        assert not z
        return None
    assert len(z)==depth
    return tuple(z)


def cursor_ref(value):
    return None if value is None else tuple(value)


def parse_slice(folder,G,begin,end,limit):
    labels=("closed-ball-slice","order","begin","requested_end","next","status","nodes","leaves",
            "resume_ancestors","setup_cpu_ns","validation_cpu_ns","walk_cpu_ns")
    rows=[s.split() for s in (folder/"kernel.stderr").read_text().splitlines()]
    assert [x[0] for x in rows]==list(labels)
    fields={k:v for k,*v in rows}
    assert fields["closed-ball-slice"]==["1"] and fields["order"]==[ORDER]
    assert (cursor(fields["begin"]),cursor(fields["requested_end"]))==(begin,end)
    stop=cursor(fields["next"])
    status,=fields["status"]
    counts={k:int(fields[k][0]) for k in labels[6:]}
    assert all(len(fields[k])==1 and counts[k]>=0 for k in labels[6:])
    assert 0<counts["nodes"]<=limit
    assert G.key(begin)<G.key(stop)<=G.key(end)
    assert (status=="end" and stop==end) or (status=="guard" and counts["nodes"]==limit and G.key(stop)<G.key(end))
    lines=(folder/"kernel.stdout").read_bytes().splitlines()
    assert len(lines)==counts["leaves"]
    previous=None
    for line in lines:
        z=tuple(map(int,line.split()))
        assert len(z)==G.n
        path=z[::-1]
        tag=G.key(path)
        assert G.key(begin)<=tag<G.key(stop)
        assert previous is None or previous<tag
        previous=tag
    return status,stop,counts


def verify_hashes(folder,receipt):
    for leaf,sha in receipt["artifacts"].items():
        assert digest((folder/leaf).read_bytes())==sha


def check_previous(lane,plan,shard,G):
    chain=sorted(p for p in lane.glob("slice-*") if p.is_dir())
    point=cursor_ref(shard["begin"])
    end=cursor_ref(shard["end"])
    records=[]
    for i,folder in enumerate(chain):
        assert folder.name==f"slice-{i:03d}"
        record=read(folder/"receipt.json")
        assert record["lane"]==shard["lane"] and record["geometry_sha"]==G.digest()==plan["geometry_sha"]
        assert record["design_plan_sha"]==digest((HERE/"plan.json").read_bytes())
        verify_hashes(folder,record)
        quota=record["visit_quota"]
        assert (folder/"descriptor.txt").read_bytes()==G.wire(quota)
        assert (folder/"cursor.txt").read_text()==path_format(point)+path_format(end)
        status,stop,counts=parse_slice(folder,G,point,end,quota)
        assert counts==record["counts"] and status==record["status"] and stop==cursor_ref(record["next"])
        point=stop
        records.append(record)
        if status=="end":
            assert i+1==len(chain)
    return point,end,records


def physical_words(folder,G,B,original):
    result=[]
    for line in (folder/"kernel.stdout").read_bytes().splitlines():
        z=list(map(int,line.split()))
        if not any(z):
            continue
        word=[sum(x*row[i] for x,row in zip(z,B,strict=True)) for i in range(G.n)]
        q,t0=original.verify(word)
        result.append(dict(q=q,t0=t0,word=word,coefficient=z,sha256=digest(vector_text(word).encode())))
    return result


def one_lane(index,deadline):
    assert os.getpriority(os.PRIO_PROCESS,0)==19
    G=geometry()
    plan=read(HERE/"plan.json")
    assert G.digest()==plan["geometry_sha"] and (G.n,G.cap)==(64,3899973)
    original=Basis.read(wire_bytes(HERE/"original.hnf.gz"))
    assert original.sha==plan["hnf_sha"]
    B=[list(map(int,line.split())) for line in (HERE/"basis.txt").read_bytes().splitlines()]
    shard=plan["shards"][index]
    lane=HERE/f"lane-{index}"
    lane.mkdir(exist_ok=True)
    point,end,records=check_previous(lane,plan,shard,G)
    worker=HERE/"closed-ball"
    plan_sha=digest((HERE/"plan.json").read_bytes())
    worker_sha=digest(worker.read_bytes())
    assert (HERE/"closed-ball.sha256").read_text().split()[0]==worker_sha
    existing=sum(r["counts"]["nodes"] for r in records)
    attempted=existing
    start=monotonic()
    rates=[r["counts"]["nodes"]/r["external_wall_s"] for r in records[-2:] if r["external_wall_s"]>1]
    while G.key(point)<G.key(end):
        left=deadline-monotonic()
        if left<7:
            break
        quota=plan["per_slice_max_visits"]
        if not rates:
            quota=min(quota,750_000_000)
        else:
            quota=min(quota,int(.90*min(rates[-2:])*(left-3)))
        if quota<1_000_000:
            break
        ordinal=len(records)
        part=lane/f"partial-{ordinal:03d}-{os.getpid()}-{int(time())}"
        part.mkdir()
        (part/"descriptor.txt").write_bytes(G.wire(quota))
        (part/"cursor.txt").write_text(path_format(point)+path_format(end))
        called,oldcpu=monotonic(),ns_child()
        with (part/"descriptor.txt").open("rb") as inp, (part/"kernel.stdout").open("wb") as out, (part/"kernel.stderr").open("wb") as err:
            try:
                completed=subprocess.run([str(worker),"--slice",str(part/"cursor.txt")],stdin=inp,stdout=out,
                                         stderr=err,timeout=max(1,deadline-monotonic()-1))
                code=completed.returncode
            except subprocess.TimeoutExpired:
                code=124
            elapsed,spent=monotonic()-called,ns_child()-oldcpu
            for handle in (out,err):
                handle.flush()
                os.fsync(handle.fileno())
        if code!=0:
            committed(part/"nonreceipt.json",encode(dict(code=code,elapsed=elapsed,cpu=spent,begin=point,
                           requested_end=end,visit_quota=quota,credit=0)))
            break
        status,stop,stats=parse_slice(part,G,point,end,quota)
        unpacked=physical_words(part,G,B,original)
        artifacts={p.name:digest(p.read_bytes()) for p in sorted(part.iterdir())}
        details=dict(lane=index,slice=ordinal,geometry_sha=G.digest(),design_plan_sha=plan_sha,worker_sha=worker_sha,
                     begin=point,requested_end=end,next=stop,status=status,counts=stats,visit_quota=quota,
                     external_wall_s=elapsed,child_cpu_s=spent,artifact_count=len(artifacts),artifacts=artifacts,
                     exact_physical_readbacks=unpacked)
        committed(part/"receipt.json",encode(details))
        final=lane/f"slice-{ordinal:03d}"
        part.replace(final)
        fd=os.open(lane,os.O_DIRECTORY|os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
        records.append(details)
        attempted+=stats["nodes"]
        print(json.dumps(dict(lane=index,slice=ordinal,status=status,visits=stats["nodes"],
              cumulative_visits=attempted,wall=elapsed,exact_physical_q=[w["q"] for w in unpacked],next=stop)),flush=True)
        qualified=[w for w in unpacked if w["q"]<G.cap]
        if qualified:
            committed(lane/f"new-hall-{ordinal:03d}.json",encode(dict(receipt_sha=digest((final/"receipt.json").read_bytes()),
                          fixture=plan["fixture"],signed=qualified,source_slice=ordinal)))
        point=stop
        if status=="end":
            break
        rates.append(stats["nodes"]/elapsed)
    timing=dict(lane=index,begin=shard["begin"],requested_end=end,next=point,
                closed=G.key(point)==G.key(end),known_prior_visits=existing,verified_visits=attempted,
                new_visits=attempted-existing,elapsed=monotonic()-start,immutable_slice_count=len(records),host=socket.gethostname())
    committed(lane/"status.json",encode(timing))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--lane",type=int)
    cli.add_argument("--deadline",type=float)
    cli.add_argument("--seconds",type=float)
    args=cli.parse_args()
    if args.lane is not None:
        one_lane(args.lane,args.deadline)
        return
    plan=read(HERE/"plan.json")
    assert args.seconds is None or 30<=args.seconds<=plan["shared_wall_seconds"]
    start=monotonic()
    end=start+(args.seconds or plan["shared_wall_seconds"])
    records=[]
    for ordinal in range(plan["lanes"]):
        handle=(HERE/f"lane-{ordinal}.log").open("ab",buffering=0)
        p=subprocess.Popen([sys.executable,"-B",__file__,"--lane",str(ordinal),"--deadline",str(end)],
                           stdout=handle,stderr=handle)
        records.append((ordinal,p,handle))
    stop=[]
    for ordinal,p,f in records:
        code=p.wait()
        stop.append((ordinal,p.pid,code))
        f.close()
    committed(HERE/"supervisor-clocks.json",encode(dict(elapsed=monotonic()-start,lanes=stop,
                       seconds=args.seconds or plan["shared_wall_seconds"],host=socket.gethostname())))
    print(stop,flush=True)
    if any(code for _,_,code in stop):
        raise SystemExit(1)


if __name__=="__main__":
    main()
