"""Certify the size of the actual fixed-head slices that survive projection."""
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic,process_time

from flint import arb,ctx,fmpz_mat
from public_forms import lower_form,verify_small_search_range
from reference import Geometry

HERE=Path(__file__).resolve().parent
ctx.prec=192


def read(path):
    return json.loads(path.read_bytes())


def digest(data):
    return sha256(data).hexdigest()


def encode(data):
    return (json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode()


def cursor(path):
    return "-1\n" if path is None else " ".join(map(str,(len(path),*path)))+"\n"


def theta_upper(x):
    scale=arb(1)
    if x<3:
        scale=(arb.pi()/x).sqrt()
        x=arb.pi()**2/x
    partial=sum((-x*j*j).exp() for j in range(1,6))
    tail=(-36*x).exp()/(1-(-13*x).exp())
    return (scale*(1+2*(partial+tail))).upper()


def count_upper(weights,energy,antipodal):
    if energy<=0:
        return 1
    bounds=[None]*len(weights)
    for t in (arb(1)/4,arb(1)/2,arb(3)/4,*map(arb,range(1,len(weights)//2+12))):
        product=t.exp()
        for i,w in enumerate(reversed(weights)):
            product*=theta_upper(t*w/energy)
            upper=((product+1)/2 if antipodal else product).upper()
            if bounds[i] is None or upper<bounds[i]:
                bounds[i]=upper
    return int((1+sum(bounds,arb(0))).upper().ceil().unique_fmpz())


def shape(matrix,budget):
    G=matrix*matrix.transpose()
    if G.det()<=0:
        raise ValueError("Singular fixed fiber")
    s,w,t=lower_form(G)
    verify_small_search_range(budget,s,w,t)
    R=fmpz_mat(t)
    W=fmpz_mat([[a*b for a in row] for row,b in zip(t,w,strict=True)])
    gram_diff=s*s*G-R.transpose()*W
    coeffs=list(gram_diff.charpoly())
    assert all((-1)**(len(w)-i)*c>0 for i,c in enumerate(coeffs))
    return Geometry(s,budget,tuple(w),tuple(tuple(row[i:]) for i,row in enumerate(t)))


def main():
    start,wall=process_time(),monotonic()
    plan=read(HERE/"plan.json")
    proof=read(HERE/"projected-screen.json")
    assert plan["fixture"]==proof["fixture"]
    head_blob=(HERE/"head.basis").read_bytes()
    head=[list(map(int,line.split())) for line in head_blob.splitlines()]
    assert len(head)==plan["head_rank"] and proof["head_sha"]==digest(head_blob)
    A=fmpz_mat(head)
    gram=A*A.transpose()
    denominator=int(proof["exact_projection_denominator"])
    assert denominator==gram.det()
    cosets=proof["cosets"]
    zero=[item for item in cosets.values() if item["zero_coset"]]
    if zero:
        prep=fmpz_mat([zero[0]["word"]])*A.transpose()*gram.inv()
        assert all(x.denominator==1 for x in prep.entries())
        assert prep*A==fmpz_mat([zero[0]["word"]])
    include_zero=bool(zero or proof["counts"].get("literal_zero"))
    priced={}
    packets=[]
    for label,budget in (("strict Approx-SVP",plan["strict_displayed_approx_cap"]),("SVP",plan["svp_cap"])):
        selected=[(key,item) for key,item in cosets.items()
                  if not item["zero_coset"] and int(item["projected_numerator"])<=budget*denominator]
        if len(selected)+include_zero>plan["maximum_affine_cosets_to_stage"]:
            priced[label]=dict(cap=budget,selected_positive_cosets=len(selected),zero_coset=include_zero,
                               evaluated_fibers=0,tractable=False,outcome="prospective coset-count guard")
            continue
        jobs=[]
        errors=[]
        inputs=[("zero",None)]*include_zero+selected
        for key,value in inputs:
            try:
                if value is None:
                    geometry=shape(A,budget)
                    begin,end=(),None
                    left=geometry.cap
                    ceiling=count_upper(geometry.weights,arb(left),True)
                else:
                    geometry=shape(fmpz_mat([*head,value["word"]]),budget)
                    begin=(1,)
                    end=geometry.after_subtree(begin)
                    remaining,_=geometry.state(begin)
                    left=arb(remaining)/geometry.scale**2
                    ceiling=count_upper(geometry.weights[:-1],left,False)
            except (ValueError,ArithmeticError) as error:
                errors.append(dict(id=key,diagnostic=str(error)))
                continue
            jobs.append((dict(id=key,begin=begin,end=end,native_visits_upper=ceiling,geometry_sha=geometry.digest(),
                              zero_coset=(value is None),raw_offset=value),geometry))
        upper=sum(job["native_visits_upper"] for job,g in jobs)
        gate=not errors and upper<=plan["certified_total_native_visit_limit"]
        outcome=("Tractable exact fibers" if jobs else "All nontrivial projected fibers excluded") if gate else "prospective visit or form guard"
        priced[label]=dict(cap=budget,selected_positive_cosets=len(selected),zero_coset=include_zero,evaluated_fibers=len(jobs),
                           errors=errors,native_visits_upper=upper,tractable=gate,outcome=outcome,
                           maximum_single_fiber_upper=max((job["native_visits_upper"] for job,g in jobs),default=0))
        if gate:
            packets=jobs
            break
    selected_label=next((label for label,entry in priced.items() if entry["tractable"]),None)
    native=HERE/"native-plan"
    native.mkdir(exist_ok=False)
    for j,(stage,g) in enumerate(packets):
        alias=f"fiber-{j:03d}"
        stage["file"]=alias
        descriptor=g.wire(stage["native_visits_upper"])
        request=(cursor(stage["begin"])+cursor(stage["end"])).encode()
        stage["descriptor_sha"]=digest(descriptor)
        stage["cursor_sha"]=digest(request)
        (native/(alias+".native")).write_bytes(descriptor)
        (native/(alias+".cursor")).write_bytes(request)
    result=dict(fixture=plan["fixture"],hnf_sha=proof["hnf_sha"],head_sha=proof["head_sha"],
                projected_screen_sha=digest((HERE/"projected-screen.json").read_bytes()),
                signed_scope="Literal fixed original H56 affine fibers of the projected admitted callback cosets.",
                priced=priced,selected_hall=selected_label,
                native_launch_passed_gate=bool(selected_label and packets),jobs=[j for j,g in packets],
                arithmetic_cpu=process_time()-start,arithmetic_wall=monotonic()-wall,
                native_wall_guard=plan["maximum_integral_wall_seconds"])
    (native/"plan.json").write_bytes(encode(result))
    print(json.dumps({k:v for k,v in result.items() if k!="jobs"}))


if __name__=="__main__":
    main()
