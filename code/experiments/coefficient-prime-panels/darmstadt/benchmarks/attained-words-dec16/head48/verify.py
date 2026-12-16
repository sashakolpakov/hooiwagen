"""Replay the four signed, closed affine 48-row head proofs from this directory."""
import argparse
import gzip
import hashlib
import json
import math
import tarfile
import time
from pathlib import Path
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
CASES = ("512-0", "512-1", "1024-0", "1024-1")
GOLDEN_INPUTS = {
    "512-0": ("3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf",
               "a0d109f23761fc7790388c1f097b37944c78c0b63026392b9f5947d7e566c30e",
               "1f9a4ccaacf7eedbc0c92974a7d16e7a0a0812d1d1e5536647b924c5d07dd1c6"),
    "512-1": ("19d52d8f7dfd33519108f26020af59fdb73d4430901798b3f018216c4881ff6d",
               "bfad96b2ddddad89ff5187712c6286130f8a5ced57bbbc48f79f0d20d1e0aec2",
               "c5fde7862aefa41827f52d2cf5efd0bd01a7081a6a8b4e0aaa6a02d20ed2b2f0"),
    "1024-0": ("f9d90473ab874961eb5c6c9160c055373044f018f6365485892df66bca380440",
               "7340effc4d8c9c9fd7ecc2331047f05dfd1efcf6886388f9306b856c8665b19c",
               "73e1c02c499789363c31040cd4fe9282cc5cf8d2673b92069cebe21775ee6cb7"),
    "1024-1": ("fa1ad152b522f044a9c20d772bfda7853cf2878fe7acf2548a6271dab7cbaf93",
               "40e9960de394cc8ad705a232853da283bd9a9dda978f7e6a970e130436d3791d",
               "d4e5eed2f967979ca132399117ed1771453c49c26fd9b0097c1867fa9e37abe0"),
}
HEAD = 48
SCALE = 4096

def require(value, reason):
    if not value:
        raise ValueError(reason)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def organizer(n, seed, modulus, root):
    powers = [1]
    for _ in range(1,n):
        powers.append(powers[-1]*root % modulus)
    require(powers[-1]*root % modulus == modulus-1, "Wrong negacyclic root")
    # HNF rows are [P,0,...] and [(-r^i mod P),e_i]. Include original wire whitespace.
    digest = hashlib.sha256(b"[")
    for i in range(n):
        first = modulus if i == 0 else (-powers[i]) % modulus
        rest = bytearray(b" 0"*(n-1))
        if i:
            rest[2*i-1] = ord("1")
        digest.update(b"["+str(first).encode()+rest+b"]\n")
    digest.update(f"]\n{n} {2*n} {seed}\n".encode() + b"[1"+b" 0"*(n-1)+b" 1]\n")
    return digest.hexdigest(), powers

def orthogonal_rows(gram):
    """Fraction-free orthogonalization. Row K[j] represents an integral orthogonal vector."""
    h = gram.nrows()
    a = [[int(x) for x in row] for row in gram.tolist()]
    k = [[int(i == j) for j in range(h)] for i in range(h)]
    norms, pivots = [], []
    last = 1
    for j in range(h):
        cur = a[j][j]
        require(cur > 0, "Singular head")
        norms.append(last*cur)
        pivots.append((cur,last))
        for i in range(j+1,h):
            aj = a[i][j]
            for c in range(j+1,i+1):
                value,remainder = divmod(cur*a[i][c]-aj*a[c][j],last)
                require(remainder == 0,"Inexact Gram division")
                a[i][c] = value
            for c in range(i+1):
                value,remainder = divmod(cur*k[i][c]-aj*k[j][c],last)
                require(remainder == 0,"Inexact row division")
                k[i][c] = value
        last = cur
    trans = fmpz_mat(k)
    readings = gram*trans.transpose()
    squared = trans*readings
    for j in range(h):
        require(k[j][j] == pivots[j][1] and readings[j,j] == pivots[j][0],
                "Wrong orthogonal row orientation")
        for i in range(h):
            require(squared[i,j] == (norms[j] if i == j else 0),"Orthogonality check")
    return trans, readings, norms, pivots

def enclosure(dot, norm):
    """Outward integer interval for SCALE*dot/sqrt(norm)."""
    val = abs(dot)*SCALE
    lo = math.isqrt(val*val//norm)
    hi = lo + (lo*lo*norm != val*val)
    return (lo,hi) if dot >= 0 else (-hi,-lo)

def classify(tops, reading, norms, triangle, rows, target, grade):
    size = len(rows)
    offset = [enclosure(r,n) for r,n in zip(reading,norms)]
    prefix_caps = []
    cap = 0
    for r,n in zip(reading,norms):
        cap += (r*r*SCALE**2+n-1)//n
        prefix_caps.append(cap)
    z = [0]*size
    nodes = outer = 0
    def visit(j, left, top):
        nonlocal nodes,outer
        nodes += 1
        if j < 0:
            outer += 1
            candidate = [w+sum(x*a for x,a in zip(z,col)) for w,col in zip(target,zip(*rows))]
            require(any(z) and sum(a*a for a in candidate)>grade,
                    "A nonzero head correction ties or improves the signed word")
            return
        lo,hi = offset[j]
        for i in range(j+1,top+1):
            if z[i]:
                a,b = triangle[i][j]
                x,y = z[i]*a,z[i]*b
                lo += min(x,y)
                hi += max(x,y)
        rad = math.isqrt(left)
        a,b = triangle[j][j]
        require(0<a<=b,"Unbounded head interval")
        # For negative z the endpoints contributed by the diagonal swap.
        bounds = ((-((rad+hi)//a),min(-1,(rad-lo)//b)),
                  (max(0,-((rad+hi)//b)),(rad-lo)//a))
        for low,high in bounds:
            for v in range(high,low-1,-1):
                if j == top and v == 0:
                    continue
                gap = max(0,lo+min(v*a,v*b),-hi-max(v*a,v*b))
                if gap <= rad:
                    z[j] = v
                    visit(j-1,left-gap*gap,top)
        z[j] = 0
    for top in reversed(tops):
        visit(top,prefix_caps[top],top)
    return nodes,outer

def run(archive,key):
    clock = time.process_time()
    n,seed = map(int,key.split("-"))
    def fetch(name):
        return archive.extractfile(key+"/"+name).read()
    src = fetch("source.gz")
    raw = gzip.decompress(src)
    data = json.loads(raw)
    target_file = fetch("record.json")
    record = json.loads(target_file)
    if n == 512:
        cfg=json.loads(fetch("initial.json"))
        modulus,root=int(cfg["p"],16),int(cfg["r"],16)
        rows=data
    else:
        modulus,root=int(data["P"],16),int(data["r"],16)
        rows=data["rows"]
    official,powers = organizer(n,seed,modulus,root)
    require((official,sha(target_file),sha(raw))==GOLDEN_INPUTS[key],
            "Organizer HNF, signed target source or original frame digest differs")
    require((record["n"],record["seed"],record["head"])==(n,seed,HEAD)
            and record["official"]==official and record["frame"]==sha(raw),"Archived fixture mismatch")
    require(len(rows)==112 and all(len(r)==n for r in rows),"Wrong full frame")
    word_record=record["results"][0]
    coeff,word,grade=word_record["coeff"],word_record["word"],word_record["q"]
    require(len(coeff)==112 and len(word)==n and [sum(z*a for z,a in zip(coeff,col)) for col in zip(*rows)]==word,
            "Physical record reconstruction")
    require(grade==sum(a*a for a in word)>0,"Wrong signed word price")
    # This evaluation is the HNF membership condition; the 112 integer-combination
    # coefficients above also establish the target's exact provenance.
    for row in [*rows,word]:
        require(sum(a*b for a,b in zip(row,powers))%modulus==0,"Outside organizer HNF")
    original=fmpz_mat(rows[:HEAD])
    change=fmpz_mat(json.loads(fetch("unimodular.json")))
    require(change.nrows()==change.ncols()==HEAD and abs(change.det())==1,"Wrong change of basis")
    reduced=change*original
    physical=[[int(x) for x in r] for r in reduced.tolist()]
    trans,base,norms,pivots=orthogonal_rows(reduced*reduced.transpose())
    # X^j gives the signed, negacyclic rotation. One global minus covers the other n.
    rotations=[word]+[[-x for x in word[-i:]]+word[:-i] for i in range(1,n)]
    literal = trans*(reduced*fmpz_mat(rotations).transpose())
    triangle=[[enclosure(int(base[i,j]),norms[j]) for j in range(i+1)] for i in range(HEAD)]
    prepared=time.process_time()
    possible=[]
    projected=literal.transpose().tolist()
    for col in projected:
        prefix=0
        tops=[]
        for j,(r,(cur,last),length) in enumerate(zip(col,pivots,norms)):
            # Pivot = cur/last; <target,b*_j> = r/last.
            r=int(r)
            if cur-2*abs(r) <= prefix*last:
                tops.append(j)
            prefix+=(r*r+length-1)//length
        possible.append(tops)
    gap_prior=json.loads(fetch("prior-gap.json"))
    require(gap_prior["official_sha256"]==official and gap_prior["target_sha256"]==sha(target_file)
            and gap_prior["source_sha256"]==sha(src)
            and gap_prior["possible_last_nonzero"]==possible,"Gap lists differ from independent prior")
    screened=time.process_time()
    residual=[]
    for i,tops in enumerate(possible):
        if tops:
            visits,leaves=classify(tops,list(map(int,projected[i])),norms,triangle,physical,rotations[i],grade)
            residual.append(dict(shift=i,top_count=len(tops),visits=visits,outer_nonzero=leaves))
    return dict(rank=n,seed=seed,squared_norm=grade,hnf=official,frame=sha(raw),record=sha(target_file),
                gap_screened=n-len(residual),left_by_gap=len(residual),remaining_levels=sum(map(len,possible)),
                residual_nodes=sum(r["visits"] for r in residual),outer_nonzero_leaves=sum(r["outer_nonzero"] for r in residual),
                shift_zero=next((r for r in residual if r["shift"]==0),None),
                unique_minimum_rotations=n,setup_cpu=prepared-clock,gap_cpu=screened-prepared,
                residual_cpu=time.process_time()-screened)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases",nargs="*",help="Optional fixture keys, e.g. 1024-1")
    args=parser.parse_args()
    keys=args.cases or CASES
    require(all(k in CASES for k in keys),"Unknown fixture")
    with tarfile.open(HERE/"fixtures.tar.gz","r:gz") as archive:
        for key in keys:
            print(json.dumps(run(archive,key),sort_keys=True),flush=True)

if __name__=="__main__":
    main()
