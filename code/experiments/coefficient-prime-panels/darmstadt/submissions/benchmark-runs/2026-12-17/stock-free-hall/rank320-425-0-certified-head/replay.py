"""Replay the rank-320 rectangular acquisition and both selected phase words."""
import gzip
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mat

here=Path(__file__).resolve().parent
campaign=here.parent
sys.path.insert(0,str(campaign.parents[2]))
from hall_assessment import PI_DIGITS,display,svp_limit
from verification import Basis,parse_vector


def load(name):
    return json.loads((here/name).read_bytes())


def unpack(path):
    return gzip.decompress(path.read_bytes())


def sha(data):
    return sha256(data).hexdigest()


def rows(data):
    return [list(map(int,line.split())) for line in data.splitlines()]


def main():
    plan,record=load("plan.json"),load("result.json")
    geometry=(here/"geometry.json").read_bytes()
    assert sha(geometry)==plan["occupancy_sha"]
    wire=unpack(campaign.parents[2]/"inputs"/(plan["hnf_sha"]+".hnf.gz"))
    basis=Basis.read(wire)
    assert basis.sha==plan["hnf_sha"] and (basis.rank,basis.index,basis.seed)==(320,425,0)
    p=plan["parameters"]
    k,n,*_=p
    assert (k,n,p[-1])==(128,320,0)
    assert p[-3]==svp_limit(n,basis.column[0])
    comparator=json.loads((campaign/"rank320-425-0-observed/public-comparison.json").read_bytes())
    leader,score=int(comparator["public_q"]),comparator["public_score"]
    assert comparator["hnf_sha"]==basis.sha
    assert p[-2]==min(leader-1,score*(score-1)) and leader<=basis.cutoff
    parent=unpack(campaign/"425-0-b56-checked-outside-d320.basis.gz")
    assert sha(parent)==plan["parent_sha"]==json.loads(geometry)["frame_sha"]
    full=rows(parent)
    assert abs(fmpz_mat(full).det())==basis.column[0]
    for row in full:
        basis.verify(row)
    V=fmpz_mat(full[:k])
    G=V*V.transpose()
    D=int(G.det())
    assert D==int(plan["exact_head_det"],16)
    pi,scale=int(PI_DIGITS),10**(len(PI_DIGITS)-1)
    assert (pi*p[-2])**k > (2*scale)**k*factorial(k//2+1)**2*D
    input_wire=(" ".join(map(str,p))+"\n").encode()+b"\n".join(parent.splitlines()[:k])+b"\n"
    assert sha(input_wire)==plan["native_input_sha"]
    archived=unpack(here/"trace.log.gz")
    assert sha(archived)==record["trace_sha"]

    with TemporaryDirectory(prefix="hooiwagen-320-head-") as tmp:
        dest=Path(tmp)
        binary=dest/"observer"
        subprocess.run(["c++","-O3","-std=c++17",str(here/"observed_rect.cpp"),"-o",str(binary)],
                       check=True,timeout=60)
        run=subprocess.run([str(binary),str(dest)],input=input_wire,capture_output=True,
                           check=True,timeout=plan["wall_budget"])
        saved=(dest/"best-approx.basis").read_bytes()
    assert sha(saved)==record["best-approx.basis"]["sha"]
    U=fmpz_mat(rows(unpack(here/"best-approx.basis.transform.gz")))
    assert abs(U.det())==1 and U*V==fmpz_mat(rows(saved))
    hits=[line.split() for line in run.stderr.splitlines() if line.startswith(b"physical ") and line.split()[4]==b"1"]
    assert len(hits)==1
    _,tour,window,event,_,q,cpu,elapsed,i,*physical=hits[0]
    assert tuple(map(int,(tour,window,q,i)))==tuple(record[key] for key in ("tour","window","q","row"))
    assert event.decode()==record["event"]
    raw=rows(saved)[int(i)]
    assert raw==list(map(int,physical)) and basis.verify(raw)==(record["q"],record["t0"])

    polynomial=parse_vector(wire.splitlines()[-1].decode())
    readout=runpy.run_path(str(here/"decimated-phase.py"))["readout"]
    rect_phase=load("phase-verified.json")["selected"]
    word,recipe=readout(raw,polynomial)[1]
    assert recipe==rect_phase["recipe"] and word==rect_phase["word"] and basis.verify(word,10097902303)[1]==36280
    baseline=json.loads((campaign/"425-0-b68-first-checked-d320.json").read_bytes())
    full_frame=unpack(campaign/"425-0-b68-first-checked-d320.basis.gz")
    assert sha(full_frame)==baseline["basis_sha"]
    full_word=baseline["best"]["Approx-SVP"]["word"]
    assert full_word==rows(full_frame)[baseline["best"]["Approx-SVP"]["row"]]
    word,recipe=readout(full_word,polynomial)[1]
    expected=json.loads((campaign/"425-0-b68-first-checked-d320-qualifying-phase.json").read_bytes())["best"]["Approx-SVP"]
    assert recipe==expected["recipe"] and word==expected["word"] and basis.verify(word,10013650501)[1]==8815
    assert int(q)<leader and display(int(q))<score and display(expected["q"])==100068
    print(json.dumps(dict(rect_raw=int(q),rect_cpu=float(cpu),rect_phase=rect_phase["q"],full_phase=expected["q"])))


if __name__=="__main__":
    main()
