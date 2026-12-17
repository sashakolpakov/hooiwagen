"""Upgrade a signed frame previously emitted from the unassisted original HNF."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import time

from flint import fmpz_mat
from run import Basis,HERE,cpu as elapsed_cpu,digest,parse_vector,phase


def read(path):
    raw=path.read_bytes()
    return gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw


def run(args):
    p=args.parent
    parent=json.loads(p.read_bytes())
    wire=read(args.basis)
    assert digest(wire)==parent['basis_sha']
    n,index,seed=parent['rank'],parent['index'],parent['seed']
    rows=[list(map(int,s.split())) for s in wire.splitlines()]
    m=len(rows)
    assert 2<=m<=n and all(len(row)==m for row in rows)
    metric=(1 if index%2 else 2) if args.centered else 0
    if metric and (n!=m or index not in (n+1,2*(n+1))):
        raise ValueError('Centered metric requires a complete prime-conductor frame')
    original=Basis.read(raw:=read(args.fixture))
    assert (original.sha,original.rank,original.index,original.seed)==(parent['hnf_sha'],n,index,seed)
    polynomial=parse_vector(raw.strip().splitlines()[-1].decode('ascii'))
    header=f'{m} {args.delta[0]} {args.delta[1]} {metric}'
    if args.block: header+=f' {args.block} {args.tours} {args.nodes}'
    elif args.fast: header+=f' {int(args.deep)} {args.swaps}'
    data=(header+'\n').encode()+wire
    program='gram_tours' if args.block else 'gram_fast' if args.fast else 'gram_frame'
    started,wall=elapsed_cpu(),time.monotonic()
    process=subprocess.run([str(args.worker.resolve())],input=data,capture_output=True,check=True,timeout=args.seconds)
    reduced=[list(map(int,s.split())) for s in process.stdout.splitlines()]
    assert len(reduced)==m and abs(fmpz_mat(reduced).det())==original.column[0]
    base=[row+[0]*(n-m) for row in reduced]
    checked=[original.verify(row) for row in base]
    prep=elapsed_cpu()-started
    best={}
    for j,row in enumerate(base):
        if args.prepare_only:
            word,recipe=row,['rotate',0]
            q,t0=checked[j]
        else:
            word,recipe=phase(row,polynomial,index)
            q,t0=original.verify(word)
        hall=('SVP' if q<=parent['svp_q_max'] else 'Approx-SVP') if q<=parent['approx_q_max'] else 'outside'
        if hall not in best or q<best[hall]['q']:
            best[hall]=dict(q=q,word=word,t0=t0,recipe=recipe,row=j,
                            donor_q=checked[j][0])
    args.output.with_suffix('.basis').write_bytes(process.stdout)
    report=dict(rank=n,index=index,seed=seed,hnf_sha=original.sha,metric=metric,basis_rank=m,
        approx_q_max=parent['approx_q_max'],svp_q_max=parent['svp_q_max'],basis_absdet=int(original.column[0]),
        basis_sha=digest(process.stdout),basis_stats=process.stderr.decode().strip(),parent_sha=digest(p.read_bytes()),
        input_basis_sha=digest(wire),delta=args.delta,prep_cpu=prep,full_cpu=elapsed_cpu()-started,
        full_wall=time.monotonic()-wall,best=best,phase_scanned=not args.prepare_only,
        native_code_sha=digest((HERE/(program+'.cpp')).read_bytes()),
        native_binary_sha=digest(args.worker.read_bytes()),block=args.block,tours=args.tours if args.block else None,
        nodes_per_block=args.nodes if args.block else None,deep=args.deep if args.fast else None,
        gram_fast_sha=digest((HERE/'gram_fast.cpp').read_bytes()) if args.block else None)
    args.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('parent',type=Path)
    p.add_argument('basis',type=Path)
    p.add_argument('--worker',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--centered',action='store_true')
    p.add_argument('--delta',nargs=2,type=int,default=(99,100))
    p.add_argument('--seconds',type=float,default=480)
    p.add_argument('--fast',action='store_true')
    p.add_argument('--deep',action='store_true')
    p.add_argument('--swaps',type=int,default=1000000)
    p.add_argument('--block',type=int)
    p.add_argument('--tours',type=int,default=2)
    p.add_argument('--nodes',type=int,default=100000)
    p.add_argument('--prepare-only',action='store_true',
                   help='save the checked frame and raw-row grades without reading phases')
    a=p.parse_args()
    if not a.fast and not a.block:
        p.error('Select --fast or --block')
    run(a)
