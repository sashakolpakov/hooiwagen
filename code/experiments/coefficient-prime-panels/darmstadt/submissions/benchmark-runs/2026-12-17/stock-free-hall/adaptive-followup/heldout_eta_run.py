"""Replay exact delayed Gram with the cached first-coordinate functional."""
import argparse
import json
from pathlib import Path
import subprocess
import time

from flint import fmpz_mat

from heldout_verify import BATCH, HERE, checked_wire, digest, from_horner
from phase_measure import phase
from search import elapsed_cpu, write


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index",type=int)
    parser.add_argument("dimension",type=int)
    parser.add_argument("--reference")
    parser.add_argument("--seconds",type=float,default=900)
    args=parser.parse_args()
    rank, target=BATCH[args.index]
    raw, hnf, modulus, site, poly, _, _=checked_wire(args.index)
    d=args.dimension
    if not 2<=d<=rank:
        parser.error("requires a valid native section dimension")
    key=f"{args.index}-0-3-4-p{d}-lazy"
    ref=HERE/f"{args.reference}.json" if args.reference else None
    controls=json.loads(ref.read_bytes()) if ref else None
    contract=" ".join(map(str,[d,3,4,*[row[0] for row in hnf[:d]]])).encode()+b"\n"
    started,wall=elapsed_cpu(),time.monotonic()
    worker=subprocess.run([str(HERE/"heldout_eta")],input=contract,capture_output=True,check=True,timeout=args.seconds)
    native_cpu=elapsed_cpu()-started
    native_wall=time.monotonic()-wall
    output=worker.stdout
    native_stats=worker.stderr.decode().strip()
    print(key,"worker complete",native_cpu,native_wall,digest(output),flush=True)
    rows=[list(map(int,line.split())) for line in output.splitlines()]
    assert len(rows)==d and all(len(row)==d for row in rows)
    assert abs(fmpz_mat(rows).det())==modulus
    physical=[row+[0]*(rank-d) for row in rows]
    assert all(from_horner(row,site,modulus)==0 for row in physical)
    name=HERE/f"{key}-eta-check.json"
    common=dict(rank=rank,index=args.index,seed=0,frame_rank=d,basis_rank=d,hnf_sha=digest(raw),
                basis_sha=digest(output),basis_absdet=modulus,basis_stats=native_stats,
                native_code_sha=digest((HERE/"heldout_eta.cpp").read_bytes()),
                native_binary_sha=digest((HERE/"heldout_eta").read_bytes()),
                phase_source_sha=digest((HERE/"phase_measure.py").read_bytes()),
                parameter_sha=digest(contract),native_cpu=native_cpu,native_wall=native_wall,
                basis_cpu=elapsed_cpu()-started,delta=[3,4],hs_functional_type="row exact")
    if controls is not None:
        assert controls["hnf_sha"]==digest(raw)
        assert (HERE/f"{args.reference}.basis").read_bytes()==output
        assert controls["basis_sha"]==digest(output)
        assert controls["basis_stats"]==native_stats
        write(name,common|dict(reference_receipt_sha=digest(ref.read_bytes()),same_frame=True,
                               comparison_scope="old preparation and validation until phase; new same plus independent verification",
                               recorded_prior_basis_cpu=controls["basis_cpu"],full_cpu=elapsed_cpu()-started,
                               full_wall=time.monotonic()-wall))
        print(name,digest(name.read_bytes()),flush=True)
        return
    from hall_assessment import svp_limit
    from verification import Basis
    baseline=Basis.read(raw)
    small,large=svp_limit(rank,modulus),baseline.cutoff
    best={}
    for j, donor in enumerate(physical):
        q,phase_recipe=phase(donor,poly,args.index)
        grade,t0=baseline.verify(q)
        hall="SVP" if grade<=small else "Approx-SVP" if grade<=large else "outside"
        if hall not in best or grade<best[hall]["q"]:
            best[hall]=dict(q=grade,word=q,t0=t0,row=j,donor_q=sum(x*x for x in donor),recipe=phase_recipe,
                            leader_q=target if hall=="Approx-SVP" else None,
                            qualifies=(hall=="SVP" or (hall=="Approx-SVP" and (target is None or grade<target))))
    result=common|dict(approx_q_max=large,svp_q_max=small,basis_min_q=min(sum(x*x for x in row) for row in rows),
                       best=best,full_cpu=elapsed_cpu()-started,full_wall=time.monotonic()-wall)
    for name in (HERE/f"{key}-eta-check.json",HERE/f"{key}-eta-check.basis"):
        if name.suffix==".json":
            write(name,result)
        else:
            name.write_bytes(output)
    print(key, {h:(v["q"],v["qualifies"]) for h,v in best.items()},digest((HERE/f"{key}-eta-check.json").read_bytes()),flush=True)


if __name__=="__main__":
    main()
