"""The three preregistered controls; no source-dependent selection."""
from fractions import Fraction as Q
from math import comb
import time
import exact as e
from kernel import compute,POWER
from readout import quadratic_roots
from field import Field

def run():
    started=time.monotonic();f=Field(2);o=f.one;z=f.zero;h=[[o,z],[z,o]]
    pure=compute(2,h,(f.scale(o,2),z,z),4,1,'pure')
    xy=compute(2,h,(z,f.scale(o,2),z),4,1,'xy')
    assert pure['T_final']==f.scale(o,4**POWER) and pure['score']==1 and not pure['accepted']
    assert xy['T_final']==f.scale(o,Q(4**POWER,comb(2*POWER,POWER)))
    assert xy['score']==Q(1,comb(2*POWER,POWER)) and xy['accepted']
    m=e.vstack(2*e.eye(4),e.mat([[0]*4 for _ in range(4)]));sat=e.saturation(m)
    assert e.mat(sat['parameter_basis'])==e.eye(4)/2
    assert e.mat(sat['basis'])==e.vstack(e.eye(4),e.mat([[0]*4 for _ in range(4)]))
    axes=quadratic_roots(f,z,o,z);assert axes['slopes']==[None,z]
    return e.encode(dict(status='PASS',pure=pure,xy=xy,fractional=dict(line=e.rows(m),saturation=sat),
                         symbolic_axes=axes,seconds=time.monotonic()-started))
