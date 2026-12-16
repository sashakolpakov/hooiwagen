"""Exhaust the original rank-128 challenge window with its pointwise physical Schur constraint."""
from argparse import ArgumentParser
from hashlib import sha256
from math import fsum,isqrt,sqrt
from pathlib import Path
from resource import RUSAGE_CHILDREN,getrusage
from shutil import which
from tempfile import TemporaryDirectory
from time import monotonic,process_time
import gzip
import json
import struct
import subprocess

from flint import fmpz_mat
from verify import HERE, N, circulant, prepare, price_classes, require


def submatrix(matrix, rows, cols):
    return fmpz_mat([[matrix[i,j] for j in cols] for i in rows])


def rounded_cholesky(matrix, denominator):
    """Produce a proposal only. The caller proves its inequality over the integers."""
    size = matrix.nrows()
    gram = [[int(value)/int(denominator) for value in row] for row in matrix.tolist()]
    triangle = [[0.0]*size for _ in range(size)]
    for i in range(size):
        for j in range(i+1):
            residue = gram[i][j] - fsum(triangle[i][k]*triangle[j][k] for k in range(j))
            triangle[i][j] = sqrt(residue) if i == j else residue/triangle[j][j]
    return triangle


def original_metric(data):
    positions = data['pos']
    free = sorted(set(range(N))-set(positions))
    columns = fmpz_mat(data['columns'])
    x = circulant(data['x'])
    gram = x*x.transpose()
    head = submatrix(gram,positions,positions)
    cross = submatrix(gram,positions,free)
    missing = submatrix(gram,free,free)
    inverse,den = missing.inv().numer_denom()
    c_inverse,c_den = columns.inv().numer_denom()
    numerator = c_inverse*(head*den-cross*inverse*cross.transpose())*c_inverse.transpose()
    numerator *= data['scale']**2
    denominator = N*den*c_den**2
    require(denominator>0, 'nonpositive Schur denominator')
    proposal = rounded_cholesky(numerator,denominator)
    size = len(positions)
    for shrink in (99999,99990,99900,99000):
        T = fmpz_mat([[round(t*shrink/100000) for t in row] for row in proposal])
        require(all(T[i,i]>0 for i in range(size)), 'nonpositive physical pivot')
        inv,dd = T.inv().numer_denom()
        # Any invertible integer matrix may precondition this test.
        pre = fmpz_mat([[(2*int(v)*(1<<48)+int(dd))//(2*int(dd)) for v in row] for row in inv.tolist()])
        require(all(pre[i,i]>0 for i in range(size)) and
                all(pre[i,j]==0 for i in range(size) for j in range(i+1,size)),
                'singular physical preconditioner')
        gap = pre*(numerator-denominator*(T*T.transpose()))*pre.transpose()
        if all(2*int(gap[i,i]) > sum(abs(int(v)) for v in row) for i,row in enumerate(gap.tolist())):
            return T
    raise ValueError('could not certify the proposed physical triangle')


def kernel_input(data, prepared, physical):
    original,numer,positions,second,D,_,_ = prepared
    size = len(positions)
    cap = data['scale']**2*data['cap']//N
    inverse,den = fmpz_mat(original).inv().numer_denom()
    inv = inverse.tolist()
    bounds = [isqrt(cap*sum(int(row[j])**2 for row in inv)//int(den)**2) for j in range(size)]
    big = data['sites'][-1][0]
    small = D//big
    require(big*sum(bounds)<(1<<125),'coefficient address exceeds accumulator')
    # A zero allowance imposes no visit cutoff in this executable.
    lines = [f'{size} {cap} 0 {small} {big}']
    for bound,row in zip(bounds,numer.tolist()):
        lines.append(f'{bound} {row[0]%small} {row[0]%big} {row[second]%257}')
    for triangle in (original,physical.tolist()):
        lines.extend(' '.join(map(str,row[:i+1])) for i,row in enumerate(triangle))
    last = isqrt(cap)//original[-1][-1]
    lines.extend(f'{i} 1 {i}' for i in range(last+1))
    return ('\n'.join(lines)+'\n').encode()


def main():
    parser=ArgumentParser()
    parser.add_argument('--formation-only',action='store_true')
    args=parser.parse_args()
    start=monotonic()
    t0=process_time()
    data=json.loads(gzip.decompress((HERE/'window.json.gz').read_bytes()))
    prepared=prepare(data)
    physical=original_metric(data)
    geom=sha256(json.dumps(physical.tolist(),default=int,separators=(',',':')).encode()).hexdigest()
    formation=process_time()-t0
    print(f'Original HNF and both exact lower triangles verified. Physical triangle SHA-256 {geom}.',flush=True)
    if args.formation_only:return
    native=kernel_input(data,prepared,physical)
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        exe=root/'two-forms'
        compiler=which('c++')
        require(compiler is not None,'a C++17 compiler is required')
        subprocess.run([compiler,'-O3','-std=c++17',HERE/'enumerate_physical.cpp','-o',exe],check=True)
        before=getrusage(RUSAGE_CHILDREN)
        result=subprocess.run([exe,root/'labels',root/'remaining'],input=native,capture_output=True,check=True)
        after=getrusage(RUSAGE_CHILDREN)
        kernel=(after.ru_utime-before.ru_utime)+(after.ru_stime-before.ru_stime)
        n,leaves,pending,_=result.stdout.splitlines()[-1].split();n=int(n)+1;leaves=int(leaves)
        require(int(pending)==0 and (root/'remaining').stat().st_size==0,'unfinished original branches')
        require((root/'labels').stat().st_size==32*leaves,'incomplete label file')
        labels=set()
        with (root/'labels').open('rb')as file:
            while chunk:=file.read(32*8192):
                for a,lo,hi,b in struct.iter_unpack('=QQQQ',chunk):
                    labels.add((a,lo+(hi<<64),b))
    unresolved,minimum=price_classes(data,prepared,labels)
    require(not unresolved,'unexcluded nonprincipal classes')
    keys=sorted(labels-{(0,0,0)})
    digest=sha256()
    for a,b,c in keys:digest.update(a.to_bytes(8,'little')+b.to_bytes(16,'little')+c.to_bytes(8,'little'))
    out=dict(original=data['hnf'],physical_triangle=geom,visits=n,nonzero_half_leaves=leaves,
             nonprincipal_labels=len(keys),class_keys=digest.hexdigest(),unresolved=0,
             smallest_label_bound=minimum,formation_cpu=formation,kernel_cpu=kernel,
             wall=monotonic()-start,full_original_squared_floor=data['cap']+1)
    print(json.dumps(out),flush=True)


if __name__=='__main__':
    main()
