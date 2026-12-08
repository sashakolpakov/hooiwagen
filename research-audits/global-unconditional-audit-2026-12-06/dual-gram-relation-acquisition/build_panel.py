"""Construct the fixed marked inputs; no acquisition or SVP code imported."""
import hashlib
import json
from pathlib import Path
import sys
import time
import sympy as sp

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent


def integer_rows(m):
    assert all(v.q==1 for v in m)
    return [[int(v) for v in row] for row in m.tolist()]


def build():
    started=time.monotonic()
    j4=sp.zeros(4)
    for i in range(3): j4[i+1,i]=1
    j4[0,3]=-1
    j=sp.diag(j4,j4)
    sqrt2=j4-j4**3
    c=sp.eye(8)
    c[:4,4:]=-sqrt2
    q=2**64
    g=c.T*sp.diag(q*sp.eye(4),sp.eye(4))*c
    cases=[]
    def add(name,gram,action,cap):
        cases.append(dict(id=name,gram=integer_rows(gram),action=integer_rows(action),cap=cap))
    add('native-algebraic-anisotropy',g,j,1)
    u=sp.ones(8,1); v=sp.Matrix([1,-1]*4); large=2**64+13
    transport=sp.eye(8)+large*u*v.T
    inverse=sp.eye(8)-large*u*v.T
    assert transport*inverse==sp.eye(8)
    add('dense-chart-transport',transport.T*g*transport,inverse*j*transport,1)
    h=2*sp.eye(4)+j4**2+2*j4**3
    physical=sp.BlockMatrix([[sp.eye(4),sp.zeros(4)],[h,4*sp.eye(4)]]).as_explicit()
    add('archived-dense-n4-q4',physical.T*physical,j,5)
    add('isotropic-decline',sp.eye(8),j,4)
    panel=dict(format='dual-gram-relation-acquisition-v1',cases=cases)
    raw=json.dumps(panel,indent=2)+'\n'
    with (ROOT/'panel.json').open('x') as out: out.write(raw)
    witness=sp.Matrix([sqrt2[i,0] for i in range(4)]+[1,0,0,0])
    provenance=dict(panel_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        construction_seconds=time.monotonic()-started,
        constructor_calls_no_svp=True,
        transported_by=integer_rows(transport),transport_inverse=integer_rows(inverse),
        anisotropy_witness=[int(x) for x in witness],
        transported_witness=[int(x) for x in inverse*witness],
        archived_source='../global_graph_fixtures.json',archived_minimum=6,
        expected_native_acquisition_rank=8,expected_isotropic_acquisition_rank=0)
    with (ROOT/'provenance.json').open('x') as out:
        json.dump(provenance,out,indent=2);out.write('\n')


if __name__=='__main__': build()
