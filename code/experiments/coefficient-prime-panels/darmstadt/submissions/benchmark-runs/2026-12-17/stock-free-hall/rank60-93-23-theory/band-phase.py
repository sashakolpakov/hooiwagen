"""Exhaustive band readout on a fixed cold, project-prepared orbit bank."""
from run import *
import numpy as np
from verification import parse_vector

b,raw=original()
polynomial=parse_vector(raw.splitlines()[-1].decode('ascii'))
receipt=ROOT/"tour55.json"
info=json.loads(receipt.read_bytes())
blob=(ROOT/"tour55.basis").read_bytes()
assert digest(blob)==info["basis_sha"]
base=[list(map(int,line.split())) for line in blob.splitlines()]
assert abs(fmpz_mat(base).det())==b.column[0] and all(b.verify(row)[0]>0 for row in base)
started,wall=elapsed_cpu(),time.monotonic()
bank=[]; labels=[]; seen=set()
for j,row in enumerate(base):
    current=row
    for r in range(IDX):
        val=tuple(current)
        canonical=val if next(x for x in val if x)>0 else tuple(-x for x in val)
        if canonical not in seen:
            seen.add(canonical)
            bank.append(val)
            labels.append((j,r))
        tail=current[-1]
        current=[x-tail*a for x,a in zip([0,*current[:-1]],polynomial[:-1])]
    assert current==row
K=np.array(bank,dtype=np.int64)
q=np.sum(K*K,axis=1)
assert all(sum(t*t for t in u)<=2**50 for u in bank)
assert np.array_equal(q,np.array([sum(t*t for t in u) for u in bank]))
# Every dot product and any partial sum has magnitude at most 2**50
# by Cauchy, so binary64 GEMM is exact on this integer bank.
M=K.astype(np.float64)
pos=np.arange(len(K))
candidate=[]; pairs=0; hit_count=0
select=np.argmin(np.where((q>=LOW)&(q<=HIGH),q,2**63-1))
if LOW <=q[select]<=HIGH:
    word=K[select].tolist(); grade,t0=b.verify(word); assert grade==q[select]
    candidate.append(dict(q=grade,t0=t0,word=word,left=labels[select],right=None,sign=0))
for i in range(0,len(K),32):
    end=min(i+32,len(K))
    gram=M[i:end]@M[i:].T
    strict=pos[i:end,None]<pos[None,i:]
    pairs+=2*int(np.count_nonzero(strict))
    front=q[i:end,None]+q[None,i:]
    for sign in [-1,1]:
        combined=front+2*sign*gram
        hit=strict&(combined>=LOW)&(combined<=HIGH)
        if not np.any(hit):continue
        hit_count+=int(np.count_nonzero(hit))
        pred=np.where(hit,combined,np.inf)
        x,y=np.unravel_index(pred.argmin(),pred.shape)
        word=(K[i+x]+sign*K[i+y]).tolist(); grade,t0=b.verify(word)
        assert grade==combined[x,y]
        candidate.append(dict(q=grade,t0=t0,word=word,left=labels[i+x],right=labels[i+y],sign=sign))
best=min(candidate,key=lambda row:row["q"],default=None)
data=dict(rank=b.rank,index=b.index,seed=b.seed,hnf=b.sha,band=[LOW,HIGH],basis_sha=digest(blob),prep_receipt_sha=digest(receipt.read_bytes()),
    orbit_bank_heading=len(bank),distinct_pair_searches=pairs,accepted_labels=hit_count,
    closest=best,clock_cpu=elapsed_cpu()-started,wall=time.monotonic()-wall,
    source_sha=digest(Path(__file__).read_bytes()))
write(ROOT/"band-phase.json",data)
print(data["orbit_bank_heading"],pairs,hit_count,best, data["clock_cpu"],flush=True)
