"""Search shifted sums of completed consecutive-section rows, verifying in the official ideal."""
import argparse
import gzip
import hashlib
import json
import os
import re
import resource
import sys
import time
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[variable]="1"
import numpy as np

from block_sections import checked_input
from section_search import WIDTHS, grade, save

PARENTS = 112
POOL = 112
PER_PARENT = 8
ROUNDS = 3


def canonical(v):
    start=next((i for i,x in enumerate(v) if x),len(v))
    end=len(v)
    while end>start and v[end-1]==0:
        end-=1
    if start==end:
        return ()
    sign=1 if v[start]>0 else -1
    return tuple(sign*x for x in v[start:end])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank",type=int,required=True,choices=WIDTHS)
    parser.add_argument("--input-dir",type=Path)
    parser.add_argument("--basis",type=Path,required=True,help="completed section-search basis in gzipped fplll format")
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--seconds",type=int,default=45)
    parser.add_argument("--replay",type=Path,help="repeat the exact measured number of parent rows from a saved correlation receipt or joint result")
    args=parser.parse_args()
    if not __debug__ or args.seconds<1: raise ValueError("Enable assertions and supply a positive budget")
    start=time.monotonic(); cpu=time.process_time()
    n=args.rank
    p, powers, cap, _, official_hash=checked_input(n,args.input_dir)
    source=gzip.decompress(args.basis.read_bytes())
    frozen=None
    if args.replay:
        record=json.loads(args.replay.read_text())
        if isinstance(record,list):
            match=next(x for x in record if x["rank"]==n)
            frozen=next(x for x in match["shift_correlations"] if x["input_decompressed_sha256"]==hashlib.sha256(source).hexdigest())
        else:
            frozen=record
        assert frozen["rank"]==n and frozen["official_hnf_sha256"]==official_hash
        assert frozen["input_decompressed_sha256"]==hashlib.sha256(source).hexdigest()
        assert len(frozen["rounds"])<=ROUNDS

    rows=[tuple(map(int,re.findall(rb"-?\d+",s))) for s in re.findall(rb"\[([^\[\]]+)\]",source)]
    width=len(rows)
    target=WIDTHS[n][-1]
    assert 1<=width<=target<n and all(len(r)==width for r in rows)
    assert all(sum(x*a for x,a in zip(r,powers))%p==0 for r in rows)
    bank=sorted({canonical(r) for r in rows},key=lambda v:(grade(v),v))[:PARENTS]
    assert bank and all(bank)
    best=bank[0]
    report=dict(rank=n,target_section_dimension=target,source_section_dimension=width,
        official_hnf_sha256=official_hash,input_decompressed_sha256=hashlib.sha256(source).hexdigest(),
        initial_squared_grade=grade(best), distinct_starting_rows=len(bank), rounds=[],
        protocol="Start from up to 112 shortest rows modulo sign and common shifts. For each parent, FFT-rank overlapping shifted sums with all other rows and retain its eight best proposals. Keep the 112 shortest distinct newly proposed or previous physical words. Three rounds or the elapsed limit. All retained proposals are verified and priced by integer arithmetic; floating selection does not certify completeness.",
        wall_budget_seconds=args.seconds)
    for iteration in range(ROUNDS):
        if frozen is None and time.monotonic()-start>=args.seconds: break
        if frozen is not None and iteration>=len(frozen["rounds"]): break
        longest=max(map(len,bank))
        transform=1<<(2*longest-1).bit_length()
        scale=2.0**max(abs(x).bit_length() for row in bank for x in row)
        matrix=np.zeros((len(bank),transform))
        for j,row in enumerate(bank):matrix[j,:len(row)]=np.asarray(row,dtype=np.float64)/scale
        spectra=np.fft.rfft(matrix,axis=1)
        lengths=np.array(list(map(len,bank)))
        norms=np.einsum("ij,ij->i",matrix,matrix)
        proposed={}
        visited=0;scored=0
        for i,row in enumerate(bank):
            if frozen is None and time.monotonic()-start>=args.seconds:break
            if frozen is not None and visited>=frozen["rounds"][iteration]["parents_scanned"]:break
            corrs=np.fft.irfft(spectra[i]*spectra.conj(),n=transform,axis=1)[:,:len(row)]
            valid=np.arange(len(row))[None,:] <= target-lengths[:,None]
            valid[i,0]=False
            scored+=int(valid.sum())
            predicted=norms[i]+norms[:,None]-2*np.abs(corrs)
            predicted[~valid]=np.inf
            ordered=np.argsort(predicted,axis=None,kind="stable")[:PER_PARENT]
            for flat in ordered:
                j,shift=divmod(int(flat),len(row))
                if not valid[j,shift]:continue
                other=bank[j]
                sign=-1 if corrs[j,shift]>0 else 1
                coeff=list(row)+[0]*max(0,len(other)+shift-len(row))
                for h,val in enumerate(other):coeff[h+shift]+=sign*val
                word=canonical(coeff)
                assert word and len(word)<=target and sum(x*a for x,a in zip(word,powers))%p==0
                proposed[word]=grade(word)
            visited+=1
        merged=set(bank)|set(proposed)
        newbank=sorted(merged,key=lambda v:(grade(v),v))[:POOL]
        best=newbank[0]
        report["rounds"].append(dict(round=iteration+1,parents_scanned=visited,
            signed_shift_pairs_scored=scored,distinct_exact_proposals=len(proposed),best_grade=grade(best)))
        if newbank==bank:break
        bank=newbank
    report.update(best_squared_grade=grade(best),best_word=list(best),qualifies=grade(best)<=cap,
        total_wall_seconds=time.monotonic()-start, process_cpu_seconds=time.process_time()-cpu,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if sys.platform=="darwin" else 1024))
    if frozen is not None:
        assert report["best_word"]==frozen["best_word"] and report["rounds"]==frozen["rounds"]
    save(args.output,report)
    print(n,width,grade(best),report["rounds"],flush=True)


if __name__=="__main__":
    main()
