"""Reference comparison only, after the blind ledger is complete."""

import time
from run import HERE, cases, manifest, p


def gram(q, x):
    return sum(u * sum(a*v for a,v in zip(row,x)) for u,row in zip(x,q))


def main():
    assert p.read(HERE/"frozen.json") == manifest()
    public=cases()
    ledger=p.read(HERE/"results.json")["cases"]
    assert [x["id"] for x in public]==[x["id"] for x in ledger] and len(ledger)==27
    path=p.EXP/"ramified_pullback_truth.json"
    refs={r["id"]:r for r in p.read(path)["cases"]}
    rows=[]
    for c,r in zip(public,ledger):
        start=time.monotonic()
        ref=refs[c["id"]]; m=ref["minimum"]; shell=set(map(tuple,ref["minima"]))
        assert len(shell)==len(ref["minima"]) and all(gram(c["G"],x)==m for x in shell)
        rez={"id":c["id"],"status":r["status"],"minimum":m,"shell_size":len(shell)}
        if r["status"]=="complete":
            for summary in (r["columns"],r["pairs"],r["raw"],r["corrected"],r["selected"],*r["anchors"]):
                if summary is None or summary["minimum"] is None: continue
                x=tuple(summary["witness"])
                assert gram(c["G"],x)==summary["minimum"] and (x in shell)==(summary["minimum"]==m)
            for k in ("columns","pairs","raw","corrected","selected"):
                rez[k]=r[k]["minimum"] if r[k] is not None else None
            rez["raw_hit"]=rez["raw"]==m
            rez["corrected_hit"]=rez["corrected"]==m
            rez["selected_hit"]=rez["selected"]==m
        rez["verification_seconds"]=round(time.monotonic()-start,5)
        rows.append(rez)
        print(rez["id"],rez["status"],rez.get("raw"),rez.get("corrected"),m)
    p.write_once(HERE/"grade_comparison.json",{"blind_ledger_sha256":p.digest((HERE/"results.json").read_bytes()),
                                               "reference_sha256":p.digest(path.read_bytes()),"cases":rows})


if __name__=="__main__":
    main()
