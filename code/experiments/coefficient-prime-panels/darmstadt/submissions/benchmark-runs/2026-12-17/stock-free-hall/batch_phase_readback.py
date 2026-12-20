"""Exact original phase scoring using split-word integer accumulation."""
from hashlib import sha256
import json
from operator import index as python_integer
from pathlib import Path
import sys
from time import monotonic, process_time

from flint import fmpz_poly
import numpy as np

LOW_MASK=(1<<32)-1
COEFF_MAX=(1<<31)-1


def orient(word, k, polynomial):
    residue=fmpz_poly(word).left_shift(k)%polynomial
    return [int(residue[j]) for j in range(polynomial.degree())]


def score(rows, polynomial, period, svp, approx):
    rows=[list(map(python_integer,row)) for row in rows]
    rank=polynomial.degree()
    assert rank<2**30 and polynomial[rank]==1 and 0<svp<approx<2**95
    relation=np.asarray([int(polynomial[j]) for j in range(rank)],dtype=np.int64)
    assert max(map(abs,relation))<=1
    best={}

    def retain(band,q,row,phase):
        item=(q,row,phase)
        assert q>0
        if band not in best or item<best[band]:
            best[band]=item

    def scalar(row,start):
        for phase in range(start,period):
            q=sum(v*v for v in orient(rows[row],phase,polynomial))
            band='SVP' if q<=svp else 'Approx-SVP' if q<=approx else 'outside'
            retain(band,q,row,phase)
        return period-start

    def at_most(hi,lo,cap):
        limit_hi,limit_lo=cap>>32,cap&LOW_MASK
        return (hi<limit_hi)|((hi==limit_hi)&(lo<=limit_lo))

    active=[]
    fallback=0
    for i,row in enumerate(rows):
        assert len(row)==rank
        if max(map(abs,row))<=COEFF_MAX:
            active.append(i)
        else:
            fallback+=scalar(i,0)
    live=np.asarray([rows[i] for i in active],dtype=np.int64).reshape(len(active),rank)
    checked=0
    for phase in range(period):
        if not active:
            break
        overflow=np.any(np.abs(live)>COEFF_MAX,axis=1)
        if np.any(overflow):
            for j in np.flatnonzero(overflow):
                i=active[int(j)]
                assert live[j].tolist()==orient(rows[i],phase,polynomial)
                fallback+=scalar(i,phase)
            active=[i for i,over in zip(active,overflow,strict=True) if not over]
            live=live[~overflow]
        if not active:
            break
        # Squares fit signed64. Accumulate their high and low words separately.
        sq=live*live
        lo=np.sum(sq&LOW_MASK,axis=1,dtype=np.int64)
        hi=np.sum(sq>>32,axis=1,dtype=np.int64)+(lo>>32)
        lo &= LOW_MASK
        low=at_most(hi,lo,svp)
        high=at_most(hi,lo,approx)
        for band,selected in (('SVP',low),('Approx-SVP',high&~low),('outside',~high)):
            if np.any(selected):
                h=int(np.min(hi[selected]))
                match=selected&(hi==h)
                l=int(np.min(lo[match]))
                row=int(np.flatnonzero(match&(lo==l))[0])
                retain(band,(h<<32)|l,active[row],phase)
        checked+=len(active)
        shifted=np.empty_like(live)
        shifted[:,0]=0
        shifted[:,1:]=live[:,:-1]
        shifted-=live[:,-1:]*relation
        live=shifted
    assert checked+fallback==len(rows)*period
    assert all(word==rows[i] for word,i in zip(live.tolist(),active,strict=True))
    return best,checked,fallback


def main():
    registry,hnf,frame,out=[Path(arg).resolve() for arg in sys.argv[1:]]
    sys.path.insert(0,str(registry))
    from hall_assessment import svp_limit
    from verification import Basis,cyclotomic,wire_bytes
    begin,wall=process_time(),monotonic()
    basis=Basis.read(wire_bytes(hnf))
    assert (basis.rank,basis.index,basis.seed)==(688,865,0)
    wire=wire_bytes(frame)
    rows=[list(map(int,line.split())) for line in wire.splitlines()]
    assert len(rows)==424
    for row in rows:
        basis.verify(row)
    modulus=fmpz_poly(list(cyclotomic(basis.index)))
    cap=svp_limit(basis.rank,basis.column[0])
    c0,w0=process_time(),monotonic()
    best,fast,fallback=score(rows,modulus,basis.index,cap,basis.cutoff)
    scoring_cpu,scoring_wall=process_time()-c0,monotonic()-w0
    reads={}
    for band,(q,row,phase) in best.items():
        v=orient(rows[row],phase,modulus)
        _,t0=basis.verify(v,q)
        reads[band]=dict(q=q,row=row,phase=phase,t0=t0,word=v)
    t0=process_time()
    samples=[0,44,60,211,423]
    for row in samples:
        observed,_,_=score([rows[row]],modulus,basis.index,cap,basis.cutoff)
        reference={}
        for phase in range(basis.index):
            q=sum(v*v for v in orient(rows[row],phase,modulus))
            band='SVP' if q<=cap else 'Approx-SVP' if q<=basis.cutoff else 'outside'
            item=(q,0,phase)
            if band not in reference or item<reference[band]:
                reference[band]=item
        assert observed==reference
    record=dict(fixture=[688,865,0],hnf_sha=basis.sha,frame_sha=sha256(wire).hexdigest(),rows=len(rows),
                exact_phases=fast+fallback,split_int64_phases=fast,flint_phases=fallback,best=reads,
                scoring_cpu=scoring_cpu,scoring_wall=scoring_wall,independent_sample_cpu=process_time()-t0,
                verified_full_phase_samples=samples,cpu=process_time()-begin,wall=monotonic()-wall)
    out.write_text(json.dumps(record,indent=2)+'\n')
    print({k:v for k,v in record.items() if k!='best'},{k:v['q'] for k,v in reads.items()},flush=True)

if __name__=='__main__':
    main()
