"""Recheck native source, binary and every first-round cursor chain before resuming."""
from run import HERE,check_previous,cursor_ref,digest,geometry,read


def main():
    request=read(HERE/"resume.json")
    plan=read(HERE/"plan.json")
    g=geometry()
    assert request["geometry_sha"]==g.digest()==plan["geometry_sha"]
    assert request["plan_sha"]==digest((HERE/"plan.json").read_bytes())
    assert request["binary_sha"]==digest((HERE/"closed-ball").read_bytes())
    assert request["r2_max_seconds"]==720
    total=0
    old=read(HERE/"supervisor-clocks.json")
    assert old["seconds"]==900 and len(old["lanes"])==4 and all(r[2]==0 for r in old["lanes"])
    for row,shard in zip(request["lanes"],plan["shards"],strict=True):
        lane=HERE/f"lane-{row['lane']}"
        assert row["lane"]==shard["lane"] and row["native_status"]==read(lane/"status.json")
        begin,end,prior=check_previous(lane,plan,shard,g)
        assert end==cursor_ref(row["exact_end"]) and begin==cursor_ref(row["cursor"])
        assert [digest((folder/"receipt.json").read_bytes()) for folder in sorted(lane.glob("slice-*"))]==row["slice_sha"]
        visits=sum(r["counts"]["nodes"] for r in prior)
        assert visits==row["visits"]
        total+=visits
    assert total==request["prior_bounded_visits"]
    print("verified",len(request["lanes"]),"continual cursor chains through",total,
          "initial visits",request["first_round_manifest_sha"],flush=True)


if __name__=="__main__":
    main()
