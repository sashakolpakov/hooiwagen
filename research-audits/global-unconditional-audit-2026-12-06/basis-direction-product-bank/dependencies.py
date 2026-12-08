"""Pinned exact cores only; no prior main/optimizer entry point is called."""
import importlib.util,sys
from pathlib import Path
OLD=Path(__file__).resolve().parent.parent/'arithmetic-rounded-products'
sys.path.insert(0,str(OLD))
from exact import *
from images import acquire,encode
from prepare import validate
spec=importlib.util.spec_from_file_location('prior_product_core',OLD/'processor.py')
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
eta,normalized,child=core.eta,core.normalized,core.child

def prepare_cached(data,work):
    original=data['input'];g,j,den,grid,witness=validate(original,work);n=int(original['n'])
    u=matrix(data['U']);integer(u);assert u.nrows()==u.ncols()==2*n and abs(u.det())==1
    c=matrix(data['C']);assert c.nrows()==c.ncols()==2*n;ci=c.inv()
    field=Field(n,work);s=field.matrix(field.zeta);assert j*c==c*blockdiag(s,s)
    gram=c.transpose()*g*c
    h=[[tuple(frac(gram[a*n,b*n+k]) for k in range(n)) for b in range(2)] for a in range(2)]
    blocks=[[field.matrix(h[a][b]).transpose() for b in range(2)] for a in range(2)]
    assert gram==vstack(hstack(*blocks[0]),hstack(*blocks[1]))
    assert all(h[a][b]==field.conj(h[b][a]) for a in range(2) for b in range(2))
    determinant=field.add(field.mul(h[0][0],h[1][1]),field.neg(field.mul(h[0][1],h[1][0])))
    iv=field.inv(determinant)
    hi=[[field.mul(iv,x) for x in row] for row in [[h[1][1],field.neg(h[0][1])],[field.neg(h[1][0]),h[0][0]]]]
    reduced=u.transpose()*g*u;index=min(range(2*n),key=lambda k:reduced[k,k]);candidate=column(u,index)
    witness=candidate
    work.charge('verified_cached_preparations');work.see(frows(u)+frows(c)+frows(ci))
    record=dict(U=mrows(u),C=mrows(c),C_inverse=mrows(ci),H=h,H_inverse=hi,chart_gram=mrows(gram),
        basis_energies=[int(reduced[k,k]) for k in range(2*n)],source=data['source'])
    return field,g,j,den,grid,[int(x) for x in witness],u,c,ci,h,hi,record
