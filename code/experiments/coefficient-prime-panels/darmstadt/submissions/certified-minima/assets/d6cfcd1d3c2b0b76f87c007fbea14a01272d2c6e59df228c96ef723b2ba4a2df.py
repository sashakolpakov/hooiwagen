"""Seal the first completed tranche and pin four exact continuation cursor chains."""
import json
from pathlib import Path
import shutil

from audit import HERE,read,encode,digest

D=HERE/"archive"
R1=HERE/"round1"


def main():
    proof=read(HERE/"independent-readback.json")
    conf=read(HERE/"plan.json")
    assert proof["supervisor"]["seconds"]==900 and all(r[2]==0 for r in proof["supervisor"]["lanes"])
    assert proof["partition_checked"] and not proof["complete_closed_original_ball"]
    assert proof["geometry_sha"]==conf["geometry_sha"] and all(r["terminal"] is not None for r in proof["lanes"])
    R1.mkdir(exist_ok=False)
    shutil.copy2(HERE/"independent-readback.json",R1/"independent-readback.json")
    shutil.copy2(D/"supervisor-clocks.json",R1/"supervisor-clocks.json")
    shutil.copy2(D/"supervisor-start.utc",R1/"supervisor-start.utc")
    shutil.copy2(D/"supervisor-end.utc",R1/"supervisor-end.utc")
    for lane in proof["lanes"]:
        shutil.copy2(D/f"lane-{lane['lane']}/status.json",R1/f"lane-{lane['lane']}.status.json")
    raw_files=sorted((p for lane in D.glob("lane-*") if lane.is_dir()
                      for part in lane.glob("slice-*") if part.is_dir() for p in part.iterdir() if p.is_file()))
    truth=raw_files+[p for p in sorted(R1.iterdir()) if p.is_file()]+[HERE/"plan.json",HERE/"frontier.json",HERE/"worker-input.txt"]
    checksum="".join(f"{digest(p.read_bytes())}  {p.relative_to(HERE)}\n" for p in truth).encode()
    (R1/"SHA256SUMS").write_bytes(checksum)
    request=dict(geometry_sha=proof["geometry_sha"],plan_sha=digest((HERE/"plan.json").read_bytes()),
                 binary_sha=proof["binary_sha"],first_round_manifest_sha=digest(checksum),
                 prior_bounded_visits=proof["visits"],r2_max_seconds=720,
                 lanes=[dict(lane=x["lane"],cursor=x["next"],exact_end=x["end"],visits=x["nodes"],
                     native_status=x["terminal"],slice_sha=[s["manifest_sha"] for s in x["slices"]]) for x in proof["lanes"]])
    (HERE/"resume.json").write_bytes(encode(request))
    print(json.dumps(dict(initial_seal=digest(checksum),visits=proof["visits"],lane_visits=[x["nodes"] for x in proof["lanes"]]),
                      indent=2),flush=True)


if __name__=="__main__":
    main()
