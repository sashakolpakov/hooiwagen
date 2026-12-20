"""Check the retained head and replay its successful width-80 tour."""
import gzip
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mat

home=Path(__file__).resolve().parent
campaign=home.parent
sys.path.insert(0,str(campaign.parents[2]))
from hall_assessment import PI_DIGITS,svp_limit
from verification import Basis,cyclotomic


def digest(data):
    return sha256(data).hexdigest()


def unpack(path):
    return gzip.decompress(path.read_bytes())


def matrix(data):
    return [list(map(int,line.split())) for line in data.splitlines()]


def verify_same_span(V,gram,rows,basis):
    W=fmpz_mat(rows)
    coefficients=gram.solve(V*W.transpose()).transpose().tolist()
    assert all(x.denominator==1 for row in coefficients for x in row)
    transform=fmpz_mat([[int(x.numerator) for x in row] for row in coefficients])
    assert transform*V==W and abs(transform.det())==1
    for row in rows:
        basis.verify(row)


def main():
    proof=(home/"geometry.json").read_bytes()
    geometry=json.loads(proof)
    plan=json.loads((home/"width80-plan.json").read_bytes())
    result=json.loads((home/"width80-result.json").read_bytes())
    assert digest(proof)==plan["occupancy_sha"]
    hnf=plan["hnf_sha"]
    original=Basis.read(unpack(campaign.parents[2]/"inputs"/(hnf+".hnf.gz")))
    assert original.sha==hnf==geometry["original_hnf_sha"]
    assert (original.rank,original.index,original.seed)==(396,397,0)
    assert cyclotomic(original.index)==(1,)*original.index
    k,n,_,_,_,width,_,_,small,cap,cycle=plan["parameters"]
    assert (k,n,width,cycle)==(128,396,80,397)
    assert cap==original.cutoff==geometry["cap"] and small==svp_limit(n,original.column[0])
    parent=unpack(campaign/"397-0-b86-checked-outside-d396.basis.gz")
    assert digest(parent)==plan["parent_sha"]==geometry["frame_sha"]
    full=matrix(parent)
    assert abs(fmpz_mat(full).det())==original.column[0]
    for row in full:
        original.verify(row)
    V=fmpz_mat(full[:k])
    gram=V*V.transpose()
    lu,_,perm,rank=gram._fflu()
    assert perm==list(range(k)) and rank==k
    assert gram.det()==int(plan["exact_head_det"],16)
    pi,scale=int(PI_DIGITS),10**(len(PI_DIGITS)-1)
    passed=[]
    for item in geometry["exact_gram_samples"]:
        d=item["rank"]
        if d>k:
            break
        D=int(lu[d-1,d-1])
        assert D==int(item["gram_det_hex"],16)
        enough=(pi*cap)**d > (2*scale)**d*factorial(d//2+1)**2*D
        assert enough==item["sufficient"]
        if enough:
            passed.append(d)
    assert passed[0]==114 and k in passed and 4*small<cap

    prior=unpack(campaign/"397-0-certified-head128-width64.basis.gz")
    saved_head=b"\n".join(prior.splitlines()[:k])+b"\n"
    assert digest(saved_head)==plan["resume_sha"]
    verify_same_span(V,gram,matrix(saved_head),original)
    payload=(" ".join(map(str,plan["parameters"]))+"\n").encode()+saved_head
    assert digest(payload)==plan["native_input_sha"]
    assert digest(unpack(home/"width80-trace.log.gz"))==result["trace_sha"]
    with TemporaryDirectory(prefix="hooiwagen-head-") as tmp:
        dest=Path(tmp)
        binary=dest/"observer"
        subprocess.run(["c++","-O3","-std=c++17",str(home/"observed_rect_prime.cpp"),"-o",str(binary)],
                       check=True,timeout=60)
        run=subprocess.run([str(binary),str(dest)],input=payload,capture_output=True,
                           check=True,timeout=plan["wall_budget"])
        saved=(dest/"best-phase-approx.basis").read_bytes()
    assert digest(saved)==result["best-phase-approx.basis"]["sha"]
    rows=matrix(saved)
    verify_same_span(V,gram,rows,original)
    events=[line.split() for line in run.stderr.splitlines() if line.startswith(b"phase ")]
    assert len(events)==1
    _,tour,window,event,q,cpu,wall,row,turn,screened,priced,*coeffs=events[0]
    assert tuple(map(int,(tour,window,q,row,turn,screened,priced))) == tuple(
        result[x] for x in ("tour","window","q","row","turn","screened","priced"))
    assert event.decode()==result["event"]
    word=list(map(int,coeffs))
    assert word==result["word"] and original.verify(word)==(result["q"],result["t0"])
    raw=rows[int(row)]
    assert original.verify(raw)[0]==result["raw_q"] and small<result["raw_q"]<=cap
    for _ in range(int(turn)):
        top=raw[-1]
        raw=[-top,*(v-top for v in raw[:-1])]
    assert raw==word
    print(json.dumps(dict(q=int(q),t0=result["t0"],native_cpu=float(cpu),
                          first_sufficient_even_head=passed[0],searched_head=k)))


if __name__=="__main__":
    main()
