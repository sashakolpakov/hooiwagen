"""Offline verification of rank-512 stock words, pair recipes and saved representatives."""
import argparse
import gzip
import hashlib
import json
import math
import struct
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
try:
    from math import sumprod as dot
except ImportError:
    def dot(x, y):
        return sum(a*b for a,b in zip(x,y))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def signed_json(obj):
    return json.dumps(obj, separators=(",", ":")).encode()


def organizer(case):
    n, m, seed = case["rank"], case["index"], case["seed"]
    require((n,m)==(512,1024) and seed in (4,5), "Unexpected fixture")
    P, r = int(case["P"],16), int(case["r"],16)
    require(pow(r,n,P)==P-1, "Wrong evaluation root")
    col = [P]+[-pow(r,j,P)%P for j in range(1,n)]
    digest = hashlib.sha256(b"[")
    for j,c in enumerate(col):
        row = [str(c)]+["1" if i==j else "0" for i in range(1,n)]
        digest.update(("["+" ".join(row)+"]\n").encode())
    digest.update((f"]\n{n} {m} {seed}\n["+" ".join(["1"]+["0"]*(n-1)+["1"])+"]\n").encode())
    require(digest.hexdigest()==case["hnf_sha"], "Organizer wire hash differs")
    rhs=n**n*P
    board=case["window"]["board"]
    require(board**(n//2)<rhs<=(board+1)**(n//2), "Incorrect organizer cutoff")
    return n,P,r,col


def verify_stock_repeat(case, summary, record, expand, member):
    """Reprice all full stock emissions on the archived 104-row input."""
    require(case["seed"] == record["seed"] == summary["seed"] and
            case["hnf_sha"] == summary["hnf"] and case["source_basis_sha"] == summary["source"],
            "Extended stock input differs")
    packed = b"".join(struct.pack("<320q", *row) for row in case["basis"])
    require(sha(packed) == record["rows_little_endian_sha256"], "Extended stock row order differs")
    clock = record["clock"]
    require(clock["allowed"] == 90 and clock["cpu"] == summary["stock_native_cpu"] and
            clock["wall"] == summary["stock_wall"], "Extended stock timing receipt differs")
    costs = []
    for coeff in record["emitted_coefficients"]:
        w = expand(coeff)
        member(w)
        costs.append(dot(w, w))
    baseline = case["stock"]
    old_count = case["timing"]["stock_emissions"]
    require(len(costs) == summary["emitted_count"] and old_count == 16 and
            min(costs[:old_count]) == baseline["q"] and
            baseline["coeff"] in record["emitted_coefficients"][:old_count], "Historical stock prefix differs")
    w = expand(record["best_coefficients"])
    require(record["best_coefficients"] in record["emitted_coefficients"] and
            w == record["best_word"] and dot(w, w) == min(costs) == summary["direct_stock"],
            "Extended stock winner differs")
    snapped = expand(record["snapshot_best_coefficients"])
    member(snapped)
    require(0 <= record["snapshot_index"] < record["snapshot_rows"] and
            dot(snapped, snapped) == record["snapshot_best_q"] and
            min(dot(snapped, snapped), min(costs)) == summary["stock_plus_all_babai"],
            "Saved snapshot winner differs")
    require(summary["historical_repair"] == case["corrected"]["q"] and
            summary["all_snapshot_rows"] == 715056 and summary["snapshots"] == 23,
            "Snapshot or historical correction record differs")
    return min(costs)


def run(case, summary, record):
    start=time.process_time()
    n,P,r,col=organizer(case)
    slots=case["slots"]
    sites=[s+32*i for s in slots for i in range(16)]
    require(len(sites)==len(set(sites))==320 and all(0<=a<n for a in sites),"Invalid coordinate chart")
    B=case["basis"]; cover=case["window"]
    require(sha(signed_json(B))==case["basis_prefix_sha"] and len(B)==104 and all(len(u)==320 for u in B),
            "Invalid stored prefix")
    require(cover["stock_tail_count"]==65536 and cover["head"]==32 and cover["slots"]==104 and
            cover["pairs"]==65536*65535,"Invalid rule dimensions")

    def physical(compact):
        z=[0]*n
        for i,t in zip(sites,compact):
            z[i]=t
        return z

    def member(z):
        head,rem=divmod(z[0]-dot(z[1:],col[1:]),P)
        value=0
        for a in reversed(z):
            value=(value*r+a)%P
        require(rem==value==0,"Physical word fails original HNF or evaluation")
        return head

    for basis_row in B:
        member(physical(basis_row))
    BT=list(zip(*B))
    def expand(c):
        require(len(c)==len(B),"Incorrect coefficient length")
        return physical([dot(c,t) for t in BT])

    def check_word(record,coeff):
        z=expand(coeff)
        require(z==record["word"] and dot(z,z)==record["q"], "Displayed signed word mismatch")
        return member(z)

    stock, direct, corrected=(case[k] for k in ("stock","direct","corrected"))
    check_word(stock,stock["coeff"])
    repeat_q = verify_stock_repeat(case, summary, record, expand, member)
    bank=case["bank_sample"]
    def sources(recipe):
        i,j,s=recipe
        require(0<=i<j<65536 and abs(s)==1,"Invalid signed pair")
        return bank[str(i)],bank[str(j)],s

    def summed(recipe):
        u,v,s=sources(recipe)
        return [x+s*y for x,y in zip(u,v)]

    check_word(direct,summed(direct["recipe"]))
    direct_grades=[]
    for i,j,s,q in direct["accepted"]:
        z=expand(summed([i,j,s]));member(z)
        require(0<dot(z,z)==q<=stock["q"],"Invalid direct qualifying pair")
        direct_grades.append(q)
    require(len(direct_grades)==len(set(tuple(t[:3])for t in direct["accepted"])) and
            min(direct_grades)==direct["q"],"Direct record differs from the saved list")

    # Recreate the producer's integer nearest-plane correction from its stored
    # triangular readings before applying it to the actual physical coefficients.
    c=summed(corrected["recipe"])
    z=expand(c)
    require(dot(z,z)==corrected["input_unrepaired_q"],"Uncorrected pair mismatch")
    u,v,s=sources(corrected["recipe"])
    readings=list(zip(*case["head_readings"]))
    unit=case["rounding_unit"]
    rounded=lambda x:(2*x+unit)//(2*unit)
    left=[rounded(dot(u,t)) for t in readings]
    right=[rounded(dot(v,t)) for t in readings]
    residual=[a+s*b for a,b in zip(left,right)]
    changes=[0]*32
    for j in reversed(range(32)):
        row=[rounded(t[j]) for t in readings]
        pivot=row[j];require(pivot>0 and not any(row[j+1:]),"Malformed triangular readings")
        changes[j]=-((2*residual[j]+pivot)//(2*pivot))
        for k in range(j+1):
            residual[k]+=changes[j]*row[k]
    require(changes==corrected["correction"] and sum(abs(x)for x in changes)==corrected["correction_l1"]<=128,
            "Deterministic head correction differs")
    c[:32]=[x+y for x,y in zip(c,changes)]
    check_word(corrected,c)

    # The Gram matrix reduces each saved row's score to a 104-dimensional exact
    # quadratic form. Each integral combination belongs to the verified organizer HNF.
    G=[[dot(u,v) for v in B] for u in B]
    blob=(HERE/f'accepted-{case["seed"]}.i32.gz').read_bytes()
    require(sha(blob)==corrected["accepted_sha"],"Accepted coefficient archive hash differs")
    raw=gzip.decompress(blob); row=struct.Struct("<104i")
    require(len(raw)==row.size*corrected["accepted_count"],"Wrong saved row count")
    grades=[];found=False;labels=set()
    for v in row.iter_unpack(raw):
        require(v not in labels,"Repeated stored representative")
        labels.add(v); found |= (v==tuple(c))
        q=dot(v,[dot(r0,v)for r0 in G])
        require(0<q<=stock["q"],"Saved corrected grade exceeds stock cap")
        grades.append(q)
    distinct = set(grades)
    require(found and min(grades)==corrected["q"] and len(distinct)==corrected["distinct_grades"],
            "Corrected winner or distinct-grade count differs")
    below_stock = sum(q < repeat_q for q in distinct)
    below_direct = sum(q < direct["q"] for q in distinct)
    require((below_stock, below_direct) == {4: (52, 17), 5: (263, 13)}[case["seed"]],
            "Distinct corrected grades below a matched cutoff differ")
    require(corrected["q"]<direct["q"]<stock["q"],"Comparison ordering differs")
    return dict(seed=case["seed"],stock=stock["q"],stock_90s_q=repeat_q,direct=direct["q"],corrected=corrected["q"],
                direct_recipes_checked=len(direct_grades),corrected_representatives_checked=len(grades),
                distinct_corrected_grades=len(distinct),distinct_below_stock_90s=below_stock,
                distinct_below_best_uncorrected_pair=below_direct,head_l1=corrected["correction_l1"],
                hnf=case["hnf_sha"],verify_cpu=round(time.process_time()-start,4))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seed", type=int, choices=(4,5))
    args=cli.parse_args()
    cases=json.loads(gzip.decompress((HERE/"cases.json.gz").read_bytes()))
    require([r["seed"]for r in cases]==[4,5],"Unexpected fixture set")
    repeat = json.loads(gzip.decompress((HERE/"stock-90.json.gz").read_bytes()))
    raw_summary = (json.dumps(repeat["summary"], indent=2)+"\n").encode()
    require(sha(raw_summary) == "62b001ae9d62dfa154ec05b31830c3d7cab43bf1d0650c7fdd61a37c13cabc9c",
            "Extended stock summary checksum differs")
    summaries = {r["seed"]: r for r in repeat["summary"]["cases"]}
    records = {r["seed"]: r for r in repeat["cases"]}
    require(set(summaries) == set(records) == {4,5}, "Extended stock fixtures differ")
    for case in cases:
        if args.seed is None or case["seed"]==args.seed:
            print(json.dumps(run(case, summaries[case["seed"]], records[case["seed"]])),flush=True)


if __name__=="__main__":
    main()
