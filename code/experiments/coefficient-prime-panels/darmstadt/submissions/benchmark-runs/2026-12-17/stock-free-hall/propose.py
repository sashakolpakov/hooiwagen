"""Find a qualifying signed word with progressively wider pruned integer balls."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import time

from flint import fmpz_mat
from run import HERE,cpu as elapsed_cpu
import sys
sys.path.insert(0,str(HERE.parents[2].parent))
from verification import Basis
from public_forms import lower_form,verify_small_search_range


def run(args):
    source=args.prepared
    run=json.loads(source.read_bytes())
    raw_basis=args.basis.read_bytes()
    if raw_basis.startswith(b'\x1f\x8b'):
        raw_basis=gzip.decompress(raw_basis)
    assert hashlib.sha256(raw_basis).hexdigest()==run['basis_sha']
    rows=[list(map(int,l.split())) for l in raw_basis.splitlines()]
    n=run['rank']
    if len(rows)!=n:
        raise ValueError('A square full frame is required')
    raw=args.fixture.read_bytes()
    if raw.startswith(b'\x1f\x8b'):
        raw=gzip.decompress(raw)
    physical=Basis.read(raw)
    b=fmpz_mat(rows)
    assert physical.sha==run['hnf_sha']
    assert abs(b.det())==physical.column[0]
    for row in rows:physical.verify(row)
    cap=args.high
    if not 1 <= args.low <= cap <= physical.cutoff:
        raise ValueError('Invalid cutoff band')
    started,wall=elapsed_cpu(),time.monotonic()
    scale,weights,triangle=lower_form(b*b.transpose())
    verify_small_search_range(cap,scale,weights,triangle)
    budget=cap*scale**2
    receipts=[]
    for power in args.power:
        profile=[min(budget,int(budget*(depth/n)**power)) for depth in range(1,n)]+[budget]
        lines=[[n,scale,cap,args.nodes],weights,*[r[i:] for i,r in enumerate(triangle)],
              [args.low,cap],profile,*rows]
        wire='\n'.join(' '.join(map(str,row)) for row in lines).encode()
        arm=elapsed_cpu()
        result=subprocess.run([str(args.worker.resolve())],input=wire,capture_output=True,
                              timeout=args.seconds)
        diag=result.stderr.decode().strip()
        receipt=dict(profile=power,native_status=result.returncode,native_summary=diag,
                     input_sha=hashlib.sha256(wire).hexdigest(),cpu=elapsed_cpu()-arm)
        receipts.append(receipt)
        if result.stdout:
            z=list(map(int,result.stdout.split()))
            assert len(z)==n
            word=[sum(x*row[j] for x,row in zip(z,rows)) for j in range(n)]
            q,t0=physical.verify(word)
            assert args.low<=q<=cap
            receipt.update(q=q,word=word,t0=t0,coefficients=z)
            break
    data=dict(index=run['index'],seed=run['seed'],rank=n,hnf_sha=physical.sha,
              band=[args.low,cap],basis_sha=run['basis_sha'],
              prep_receipt_sha=hashlib.sha256(source.read_bytes()).hexdigest(),
              CPU=elapsed_cpu()-started,wall=time.monotonic()-wall,attempts=receipts)
    args.output.write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('prepared',type=Path)
    p.add_argument('basis',type=Path)
    p.add_argument('low',type=int)
    p.add_argument('high',type=int)
    p.add_argument('--worker',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--power',nargs='+',type=float,default=[2,1.7,1.4,1.2,1.0,0.85])
    p.add_argument('--nodes',type=int,default=30_000_000)
    p.add_argument('--seconds',type=float,default=45)
    run(p.parse_args())
