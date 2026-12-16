"""Verify the exact first two shells and optimal ordinary basis of the rank-64 seed-zero ideal."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from flint import fmpz_mat

DIR = Path(__file__).resolve().parent
def nums(line):
    return list(map(int, re.findall(rb"-?\d+", line)))
def diagonal(values):
    return fmpz_mat([[x if i==j else 0 for j in range(64)] for i,x in enumerate(values)])
def rotations(x):
    for _ in range(128):
        yield tuple(x)
        x=[-x[-1],*x[:-1]]
def run(only_setup):
    expected=json.loads((DIR/'measurements.json').read_text())
    blob=gzip.decompress((DIR/'official.hnf.gz').read_bytes())
    assert hashlib.sha256(blob).hexdigest()==expected['official']
    lines=blob.splitlines()
    O=[nums(line) for line in lines[:64]]
    assert len(lines)==67 and nums(lines[-2])==[64,128,0] and nums(lines[-1])==[1]+[0]*63+[1]
    P=O[0][0]
    powers=[pow(-O[1][0],i,P) for i in range(64)]
    def check(x):
        assert len(x)==64 and sum(a*b for a,b in zip(x,powers))%P==0
    for i,row in enumerate(O):
        check(row)
        assert row[1:]==[int(i==j) for j in range(1,64)]
    assert pow(powers[1],64,P)==P-1
    basis=[nums(s) for s in gzip.decompress((DIR/'basis.gz').read_bytes()).splitlines() if nums(s)]
    C=fmpz_mat(basis)
    assert C.nrows()==C.ncols()==64 and abs(C.det())==P
    for row in basis:check(row)
    payload=gzip.decompress((DIR/'triangle.gz').read_bytes())
    (scale,cap,guard),d,e,box,*rows=[nums(line) for line in payload.splitlines()]
    assert scale==32768 and cap==4927443 and guard>0
    raw_words=gzip.decompress((DIR/'through-cap.json.gz').read_bytes())
    assert hashlib.sha256(raw_words).hexdigest()==expected['signed_physical_sha']
    ordered=list(map(tuple,json.loads(raw_words)))
    archive=set(ordered)
    assert len(ordered)==len(archive)==256
    first=set()
    second=set()
    for word in archive:
        check(word)
        grade=sum(t*t for t in word)
        assert grade in (4906283,4927443)
        (first if grade==4906283 else second).add(word)
    assert first==set(rotations(next(iter(first))))
    assert second==set(rotations(next(iter(second))))
    first_rows=list(rotations(next(iter(first))))[:64]
    assert abs(fmpz_mat(first_rows).det())==P*233368087553
    basis_ids=json.loads((DIR/'basis-selection.json').read_text())
    assert len(basis_ids)==len(set(basis_ids))==64
    solution=[ordered[i] for i in basis_ids]
    assert sum(w in first for w in solution)==49
    assert abs(fmpz_mat(solution).det())==P
    A=fmpz_mat(rows)
    assert all(A[i,i]==scale and all(A[i,j]==0 for j in range(i)) for i in range(64))
    G=C*C.transpose()
    inv=G.inv()
    assert min(d)>0 and min(e)>=0 and all((b+1)**2 > cap*inv[i,i] for i,b in enumerate(box))
    rot=fmpz_mat([[-r[-1],*r[:-1]] for r in basis])*C.inv()
    assert all(v.q==1 for v in rot.entries())
    T=fmpz_mat(64,64,[int(v) for v in rot.entries()])
    I=diagonal([1]*64)
    F=A.transpose()*diagonal(d)*A
    E=A.transpose()*diagonal(e)*A
    total=diagonal([0]*64)
    U=I
    for _ in range(64):
        total+=U*E*U.transpose()
        U=U*T
    assert U==-I
    for form in [scale**2*G-F,64*scale**2*G-total]:
        assert form==form.transpose() and all(a>0 for a in (-form).charpoly())
    print('Verified official HNF, both listed signed orbits, attained 49+15 basis, first-orbit index and enumeration geometry.', flush=True)
    if only_setup:return
    shell=set()
    with tempfile.TemporaryDirectory() as path:
        exe=Path(path)/'enumerate'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(DIR/'orbit.cpp'),'-o',str(exe)],check=True)
        walk=subprocess.run([str(exe),'0','1'],input=payload,capture_output=True,check=True)
        for s in walk.stdout.splitlines():
            coeff=nums(s)
            assert len(coeff)==64
            word=list(map(int,(fmpz_mat([coeff])*C).tolist()[0]))
            grade=sum(a*a for a in word)
            if 0<grade<=cap:
                check(word)
                shell.update(rotations(word))
    assert shell==archive
    nodes,leaves,upper=nums(walk.stderr)
    assert len(walk.stdout.splitlines())==leaves
    print(json.dumps(dict(signed_by_grade={4906283:len(first),cap:len(second)},
                          optimal_basis_max_q=cap,nodes=nodes,leaves=leaves,
                          upper_nodes=upper,shell_sha256=expected['signed_physical_sha'])))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with Python assertions enabled')
    args=argparse.ArgumentParser()
    args.add_argument('--geometry-only',action='store_true')
    run(args.parse_args().geometry_only)
