"""Reprice the two physical rank-256 sections using the public radial proof."""
import argparse
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

from flint import arb, ctx, fmpq, fmpz_mat

HERE = Path(__file__).resolve().parent
N = 256

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def matrix_for_section(P, root, n):
    stride, first = n//128, (1 if n==512 else 2)
    target = (pow(root,first,P)-pow(root,147,P))%P
    child_root = pow(root,stride,P)
    readings = [pow(child_root,i,P) for i in range(128)]
    readings += [target*r%P for r in readings]
    rows = [[0]*256 for _ in range(256)]
    rows[0][0] = P
    for j in range(1,256):
        rows[j][j]=1
        rows[j][0]=-readings[j]%P
    # Interleave the two half-packets of (1+Y^64)b in their natural coefficient order.
    def compress(row):
        a,b=row[:128],row[128:]
        return a+[u-v for u,v in zip(b[:64],b[64:])]+[u+v for u,v in zip(b[:64],b[64:])]
    assert all(sum(a*r for a,r in zip(v,readings))%P==0 for v in rows)
    det=abs(int(fmpz_mat([compress(v) for v in rows]).det()))
    assert det==P*2**64
    return readings,det

def audit_saved_basis(path, readings, P, det, got):
    import numpy as np
    assert digest(path)==got['basis_sha']
    B=np.load(path,allow_pickle=False).tolist()
    assert len(B)==256 and all(len(v)==256 for v in B)
    for v in B:
        u,t=v[128:192],v[192:]
        twice=[i+j for i,j in zip(u,t)]+[j-i for i,j in zip(u,t)]
        assert all(b%2==0 for b in twice)
        a=v[:128];b=[k//2 for k in twice]
        assert sum(k*k for k in v)==sum(k*k for k in a)+2*sum(k*k for k in b)
        assert sum(k*r for k,r in zip(a+b,readings))%P==0
    assert abs(int(fmpz_mat(B).det()))==det

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('packing',type=Path,help='public cumulative-packing directory')
    ap.add_argument('--bases',type=Path,help='optional path to private first-sweep/{512,1024}/basis.npy')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args();src=args.packing.resolve()
    spec=json.loads((HERE/'sources.json').read_bytes())
    for name,expected in spec['public'].items():
        assert digest(src/name)==expected,(name,'public source mismatch')
    sys.path.insert(0,str(src))
    import volume_radial as vol
    import verify
    assert verify.D==src and vol.D==src
    started=time.process_time()
    angular=verify.read(src/'certificate-256.json')
    row=verify.read(src/'volume_radial.json')['256']
    # Full public dimension-256 proof, including the harmonic and angular checks.
    vol.check(N,row)
    s,H=fmpq(angular['s']),fmpq(row['H'])
    l=fmpq(4,3)
    byrank={}
    for case in spec['sections']:
        n=case['ambient']
        original,=[x for x in verify.read(src/f'certificate-{n}.json')['cases'] if x['seed']==0]
        assert case['hnf_sha']==original['original']
        P=verify.official_digest(n,0,original);root=int(original['root'],16)
        readings,covol=matrix_for_section(P,root,n)
        if args.bases:audit_saved_basis(args.bases/str(n)/'basis.npy',readings,P,covol,case)
        results=[]
        for bits in (320,640):
            ctx.prec=bits
            integral=vol.angular(N,N//4,l,H,s,angular['root_boxes'],128,24)
            assert integral<0
            def moment(t):
                x=arb(t)
                return 2*(x.exp()-1-x)/x**2
            penalty=moment(2*l)/moment(l)**2
            value=2*(1-arb(H))*(arb(math.factorial(128)*covol)*arb(fmpq(angular['harmonic_ratio']))*penalty).root(128)/arb.pi()
            q=value.floor().unique_fmpz()
            assert q is not None and q<value<q+1
            results.append(dict(bits=bits,ceiling=int(q),bound=value.str(40),signed_angular_upper=integral.upper().str(10)))
        assert results[0]['ceiling']==results[1]['ceiling'] and case['stated_floor']<=results[0]['ceiling']<case['previous_ceiling']
        byrank[n]=dict(covolume_over_P=2**64,gram_determinant_over_P_squared=2**128,verified_hnf=case['hnf_sha'],bounds=results)
    out=dict(ordinary_dimension=N,precision_bits=[320,640],cpu_seconds=time.process_time()-started,private_frames_rechecked=bool(args.bases),sections=byrank)
    if args.output:args.output.write_text(json.dumps(out,indent=2)+'\n')
    print([(n,row['bounds'][0]['ceiling']) for n,row in byrank.items()],out['cpu_seconds'])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    main()
