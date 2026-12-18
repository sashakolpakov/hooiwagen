"""Freeze an exact disjoint antipodal partition with numerically balanced cursor ranges."""
from hashlib import sha256
from math import exp,isqrt,lgamma,log,pi
import json
from pathlib import Path
import sys
from time import monotonic,process_time

from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/"hooiwagen-benchmarks").is_dir())
DARM=ROOT/"hooiwagen-benchmarks/code/experiments/coefficient-prime-panels/darmstadt"
SUB=DARM/"submissions"
sys.path[:0]=[str(DARM),str(SUB)]
from hall_assessment import svp_limit
from public_forms import lower_form,verify_small_search_range
from reference import Geometry,ORDER
from verification import Basis,parse_vector,wire_bytes

Q=3899973
N=64
LANES=4
QUOTA_MAX=2_000_000_000
WALL_SECONDS=900
HNFSHA="a7646537a95636b1a7cae1007bb8658f280d897a1689390fc4241310402002d0"
BASIS_SHA="108230e696c4ced7068e6aa933a85dac13881394a2bb75eba71697c396e511df"
NATIVE_SHA="ea033bfbaa587cacfd8be1d2b11f242c5196699af4ffd9de5446beb2d00336e9"


def sha(raw):
    return sha256(raw).hexdigest()


def save(path,value):
    path.write_text(json.dumps(value,indent=2)+"\n")


def frontier(g,divisor):
    sigma=log(g.scale)*2.
    const=[None]*(g.n+1)
    for d in range(g.n):
        terms=[]
        accum=0.
        for k in range(1,g.n-d+1):
            accum+=log(g.weights[g.n-d-k])
            terms.append(k/2*(log(pi)-sigma)-lgamma(k/2+1)-accum/2)
        const[d]=terms

    def estimate(d,remaining,signed):
        if d==g.n or remaining==0:
            return 1.
        R=log(remaining)/2
        return 1 + (1. if signed else .5)*sum(exp(a+(k+1)*R) for k,a in enumerate(const[d]))

    bound=estimate(0,g.budget,False)/divisor
    atoms=[]
    splits=0
    def walk(path,remaining,signed):
        nonlocal splits
        d=len(path)
        volume=estimate(d,remaining,signed)
        if volume<=bound or d==g.n:
            atoms.append(dict(kind="subtree",cursor=path,remaining=remaining,signed=signed,proxy=volume))
            return
        splits+=1
        atoms.append(dict(kind="single-node",cursor=path,remaining=remaining,signed=signed,proxy=1.))
        i,offset,nearest=g.center(path)
        radius=isqrt(remaining//g.weights[i])
        lower=-((radius+offset)//g.scale)
        upper=(radius-offset)//g.scale
        assert lower<=nearest<=upper
        if not signed:
            assert nearest==0 and offset==0
            lower=0
        for z in (*range(nearest,upper+1),*range(nearest-1,lower-1,-1)):
            cost=(g.scale*z+offset)**2*g.weights[i]
            assert cost<=remaining
            walk(path+(z,),remaining-cost,signed or z!=0)
    walk((),g.budget,False)
    assert len(atoms)<20000 and len(atoms)>LANES
    keys=[g.key(a["cursor"]) for a in atoms]
    assert keys==sorted(set(keys))
    weights=[0.0]
    for a in atoms:
        assert g.state(a["cursor"])==(a["remaining"],a["signed"])
        weights.append(weights[-1]+a["proxy"])
    marks=[0]+[min(range(1,len(atoms)),key=lambda i:abs(weights[i]-weights[-1]*fraction/LANES))
               for fraction in range(1,LANES)]+[len(atoms)]
    assert marks==sorted(set(marks))
    shards=[]
    for i,(a,b) in enumerate(zip(marks,marks[1:])):
        begin=atoms[a]["cursor"]
        end=atoms[b]["cursor"] if b<len(atoms) else None
        assert g.key(begin)<g.key(end)
        shards.append(dict(lane=i,begin=begin,end=end,atom_ordinals=[a,b],
                           sum_continuous_estimated_visits=weights[b]-weights[a],
                           subtree_atoms=sum(x["kind"]=="subtree" for x in atoms[a:b]),
                           single_ancestor_atoms=sum(x["kind"]=="single-node" for x in atoms[a:b])))
    assert shards[0]["begin"]==() and shards[-1]["end"] is None
    return atoms,shards,estimate(0,g.budget,False),bound


def main():
    started,wall=process_time(),monotonic()
    literal=wire_bytes(HERE/"original.hnf.gz")
    original=Basis.read(literal)
    assert [original.rank,original.index,original.seed]==[64,160,4] and original.sha==HNFSHA
    assert svp_limit(N,original.column[0])==4635160
    source=(HERE/"acquisition.json").read_bytes()
    historical=(HERE/"ordinary-20b.json").read_bytes()
    record=json.loads(historical)
    assert record["completed_visits"]==20_000_000_000 and record["complete_closed_original_ball"] is False
    cold=json.loads(source)
    assert cold["input_sha256"]==original.sha and cold["basis_source"]=="cold HNF"
    data=(HERE/"basis.txt").read_bytes()
    assert sha(data)==BASIS_SHA
    prices=json.loads((HERE/"frame-prices.json").read_bytes())
    assert prices["full_source_sha"]==sha(source) and prices["ordinary_20b_sha"]==sha(historical)
    selector=next(r for r in prices["verified"] if r["ordered_sha"]==BASIS_SHA)
    assert selector["source"]=="B52-terminal" and selector["phase"]==0 and selector["order"]=="dual"
    rows=[list(map(int,line.split())) for line in data.splitlines()]
    B=fmpz_mat(rows)
    assert len(rows)==N and all(len(row)==N for row in rows) and abs(B.det())==original.column[0]
    for row in rows:
        original.verify(row)
    word=parse_vector((HERE/"pending.txt").read_text())
    assert original.verify(word,Q)[1] in (-2435,2435)
    C=fmpz_mat([word])*B.inv()
    assert all(v.denominator==1 for v in C.entries()) and C*B==fmpz_mat([word])
    G=B*B.transpose()
    S,W,T=lower_form(G)
    verify_small_search_range(Q,S,W,T)
    lower=fmpz_mat(T)
    scaled=fmpz_mat([[v*w for v in row] for row,w in zip(T,W)])
    residual=S*S*G-lower.transpose()*scaled
    perm,L,D,U=residual.fflu()
    assert perm.is_one() and L.transpose()==U
    assert all(L[i,i]>0 and D[i,i]==L[i,i]*(L[i-1,i-1] if i else 1) for i in range(N))
    g=Geometry(S,Q,tuple(W),tuple(tuple(row[i:]) for i,row in enumerate(T)))
    antipodal=tuple(reversed(list(map(int,C.entries()))))
    if next(v for v in antipodal if v)!=abs(next(v for v in antipodal if v)):
        antipodal=tuple(-v for v in antipodal)
    assert g.state(antipodal)[0]>=0
    descriptor=g.wire(QUOTA_MAX)
    (HERE/"worker-input.txt").write_bytes(descriptor)
    assert sha((HERE/"closed_ball_resumable.cpp").read_bytes())==NATIVE_SHA
    atoms,shards,approx,cut=frontier(g,96)
    for shard in shards:
        shard["contains_old_witness_leaf"]=g.key(shard["begin"])<=g.key(antipodal)<g.key(shard["end"])
    assert sum(s["contains_old_witness_leaf"] for s in shards)==1
    save(HERE/"frontier.json",dict(atoms=atoms,approximate_split_gate=cut,
                                  approximation_root=approx,shards=shards,algorithm="exact legal suffixes; numeric suffix volumes for work balance"))
    info=dict(fixture=[64,160,4],hnf_sha=HNFSHA,basis_sha=BASIS_SHA,acquisition_sha=sha(source),
              historical_20b_sha=sha(historical),historical_credit=0,priced_frame_source=selector["source"],
              rounded_proxy=selector["pricing"]["continuum_single"],geometry_sha=g.digest(),tree_order=ORDER,
              descriptor_sha=sha(descriptor),source_sha=NATIVE_SHA,frontier_sha=sha((HERE/"frontier.json").read_bytes()),
              original_cap=Q,svp_cutoff=4635160,determinant=str(original.column[0]),lower_form_positive=True,
              original_memberships=N,known_input_antipodal_cursor=antipodal,
              known_input_hnf_t0=original.verify(word)[1],lanes=LANES,
              per_slice_max_visits=QUOTA_MAX,shared_wall_seconds=WALL_SECONDS,shards=shards,
              arithmetic_cpu=process_time()-started,arithmetic_wall=monotonic()-wall)
    save(HERE/"plan.json",info)
    print(json.dumps({k:v for k,v in info.items() if k not in ("determinant","known_input_antipodal_cursor")},indent=2))


if __name__=="__main__":
    main()
