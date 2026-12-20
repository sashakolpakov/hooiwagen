"""Check projected-tour transient and terminal physical words with the full CPU bill."""
import argparse
import json
from pathlib import Path
import subprocess
import time

from flint import fmpz_mat

from heldout_verify import BATCH, HERE, checked_wire, digest, from_horner
from search import elapsed_cpu
from phase_measure import phase


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("key")
    p.add_argument("--block", type=int, default=58)
    p.add_argument("--tours", type=int, default=4)
    p.add_argument("--nodes", type=int, default=900000)
    p.add_argument("--seconds", type=float, default=360)
    a = p.parse_args()
    receipt = (HERE / f"{a.key}.json").read_bytes()
    source = json.loads(receipt)
    wire = (HERE / f"{a.key}.basis").read_bytes()
    assert digest(wire) == source["basis_sha"]
    n, d, index, seed = source["rank"], source["basis_rank"], source["index"], source["seed"]
    raw, hnf, modulus, site, poly, _, _ = checked_wire(index)
    assert digest(raw) == source["hnf_sha"]
    small, large = source["svp_q_max"], source["approx_q_max"]
    trace = f"{index}-{seed}-trace-d{d}-b{a.block}-t{a.tours}-n{a.nodes}"
    target = BATCH[index][1]
    metric = source.get("metric", 0)
    run = [str(HERE / "heldout_trace")]
    inputs = (" ".join(map(str,[d,99,100,metric,a.block,a.tours,a.nodes,small,large])) + "\n").encode() + wire
    begun, wall = elapsed_cpu(), time.monotonic()
    try:
        result = subprocess.run(run,input=inputs,capture_output=True,check=False,timeout=a.seconds)
        output, stats, outcome = result.stdout, result.stderr, result.returncode
    except subprocess.TimeoutExpired as stop:
        output, stats, outcome = b"", stop.stderr or b"", "guard"
    worker_cpu = elapsed_cpu() - begun
    worker_wall = time.monotonic() - wall

    def hit(word, event, tour, block, noted_cpu=None, expected=None):
        q = sum(x*x for x in word)
        if expected is not None:
            assert q==expected
        assert len(word)==n and q>0 and from_horner(word,site,modulus)==0
        first, residue = divmod(word[0]-sum(x*row[0] for x,row in zip(word[1:],hnf[1:])),modulus)
        assert residue==0
        band = "SVP" if q<=small else "Approx-SVP" if q<=large else "outside"
        qualifies = band == "SVP" or (band == "Approx-SVP" and (target is None or q<target))
        return dict(q=q,word=word,t0=first,hall=band,qualifies=qualifies,event=event,tour=tour,window=block,
                    process_cpu_at_emit=noted_cpu)

    (HERE / f"{trace}.stderr").write_bytes(stats)
    observed=[]
    terminal={}
    records={}
    for line in stats.decode().splitlines():
        items=line.split()
        if not items or items[0]!="physical" or len(items)!=7+d:
            continue
        _, tour, block, event, band, grade, seen, *coords=items
        word=[*map(int,coords),*[0]*(n-d)]
        observed.append(hit(word,event,int(tour),int(block),float(seen),int(grade)))
    for record in observed:
        band=record["hall"]
        old=records.get(band)
        if old is None or record["q"]<old["q"]:
            records[band]=record
    if outcome==0:
        frame=[list(map(int,row.split())) for row in output.splitlines()]
        assert len(frame)==d and all(len(row)==d for row in frame) and abs(fmpz_mat(frame).det())==modulus
        for j, donor in enumerate(frame):
            donor += [0]*(n-d)
            assert from_horner(donor,site,modulus) == 0
            view, recipe = phase(donor,poly,index)
            answer=hit(view,"terminal_phase",a.tours,j)|dict(recipe=recipe)
            band=answer["hall"]
            old=terminal.get(band)
            if old is None or answer["q"]<old["q"]:
                terminal[band]=answer
        (HERE / f"{trace}.basis").write_bytes(output)
    observations=next((int(l.split()[1]) for l in stats.decode().splitlines() if l.startswith("physical_observations ")),None)
    capsule=dict(rank=n,index=index,seed=seed,hnf_sha=source["hnf_sha"],
                 input_basis_sha=digest(wire),parent_sha=digest(receipt),frame_rank=d,
                 approx_q_max=large,svp_q_max=small,approx_leader_q=target,source_key=a.key,
                 source_files={p:digest((HERE/p).read_bytes()) for p in ["heldout_trace.cpp","heldout_window.hpp","gram_tours.cpp","gram_fast.cpp","heldout_trace_run.py"]},
                 binary_sha=digest((HERE/"heldout_trace").read_bytes()),stdin_sha=digest(inputs),stderr_sha=digest(stats),
                 basis_sha=digest(output) if outcome==0 else None,block=a.block,tours=a.tours,nodes=a.nodes,metric=metric,
                 exit_status=outcome,worker_cpu=worker_cpu,worker_wall=worker_wall,full_cpu=elapsed_cpu()-begun,
                 full_wall=time.monotonic()-wall,observations=observations,transients=observed,best_transient=records,best_terminal=terminal)
    evidence=(HERE / f"{trace}.json")
    evidence.write_text(json.dumps(capsule,indent=2)+"\n")
    print(evidence,digest(evidence.read_bytes()),outcome,observations)
    print("transient", {h:(x["q"],x["qualifies"]) for h,x in records.items()},
          "terminal", {h:(x["q"],x["qualifies"]) for h,x in terminal.items()},
          "CPU",capsule["full_cpu"],"wall",capsule["full_wall"])


if __name__ == "__main__":
    main()
