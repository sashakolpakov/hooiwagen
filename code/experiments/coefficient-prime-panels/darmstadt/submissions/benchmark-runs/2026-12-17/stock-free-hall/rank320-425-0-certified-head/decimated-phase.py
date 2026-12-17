"""Exact Hooiwagen phase prices in five residue channels for conductor 425."""
from math import isqrt

import numpy as np
from flint import fmpz_mat

ORDER=425
STRIDE=5
CHILD_ORDER=85
CHILD_RANK=64
RANK=STRIDE*CHILD_RANK

def phase_table(row,polynomial):
    assert len(row)==RANK and len(polynomial)==RANK+1
    assert all(x==0 for degree,x in enumerate(polynomial) if degree%STRIDE)
    child=list(polynomial[::STRIDE])
    assert len(child)==CHILD_RANK+1 and child[-1]==1
    child_tail=child[:-1]
    tables=[]
    for channel in range(STRIDE):
        start=list(row[channel::STRIDE])
        current=start
        orbit=[]
        for _ in range(CHILD_ORDER):
            orbit.append(current)
            high=current[-1]
            current=[x-high*c for x,c in zip([0,*current[:-1]],child_tail)]
        assert current==start
        tables.append(orbit)
    return tables

def assemble(table,turn):
    turns,offset=divmod(turn,STRIDE)
    channels=[table[(out-offset)%STRIDE][(turns+(out<offset))%CHILD_ORDER]
              for out in range(STRIDE)]
    return [int(x) for coordinates in zip(*channels) for x in coordinates]

def phase_score(table,turn):
    turns,offset=divmod(turn,STRIDE)
    return sum(int(x)*int(x) for out in range(STRIDE)
               for x in table[(out-offset)%STRIDE][(turns+(out<offset))%CHILD_ORDER])

def wide_readout(table):
    channels=[fmpz_mat(orbit) for orbit in table]
    cross={}
    for s in range(STRIDE):
        for t in range(s+1):
            gram=channels[s]*channels[t].transpose()
            cross[s,t]=gram
            cross[t,s]=gram.transpose()
    offsets=[[
        ((out-s)%STRIDE,(j+(out<s))%CHILD_ORDER)
        for out in range(STRIDE)
    ] for j in range(CHILD_ORDER) for s in range(STRIDE)]
    diagonals=[phase_score(table,k) for k in range(ORDER)]
    single_turn=min(range(ORDER),key=diagonals.__getitem__)
    single=assemble(table,single_turn)
    single_recipe=["rotate",single_turn]
    best_q=diagonals[single_turn]
    choice=None
    for i,left in enumerate(offsets):
        for j in range(i,ORDER):
            dot=sum(int(cross[a,b][s,t]) for (a,s),(b,t) in zip(left,offsets[j]))
            base=diagonals[i]+diagonals[j]
            for sign in (-1,1):
                q=base+2*sign*dot
                if 0<q<best_q:
                    best_q=q
                    choice=i,sign,j
    if choice is None:
        return (single,single_recipe),(single,single_recipe)
    i,sign,j=choice
    best=[a+sign*b for a,b in zip(assemble(table,i),assemble(table,j))]
    assert sum(x*x for x in best)==best_q
    return (single,single_recipe),(best,["two rotations",i,sign,j])

def readout(row,polynomial):
    table=phase_table(row,polynomial)
    largest=max(abs(x) for orbit in table for coordinates in orbit for x in coordinates)
    safe=isqrt((2**63-1)//(5*RANK))
    if largest>safe:
        return wide_readout(table)
    channels=np.asarray(table,dtype=np.int64)
    cross={}
    for s in range(STRIDE):
        for t in range(s+1):
            gram=channels[s]@channels[t].T
            cross[s,t]=gram
            cross[t,s]=gram.T
    blocks=np.zeros((STRIDE,CHILD_ORDER,STRIDE,CHILD_ORDER),dtype=np.int64)
    for s in range(STRIDE):
        for t in range(STRIDE):
            destination=blocks[s,:,t,:]
            for out in range(STRIDE):
                gram=cross[(out-s)%STRIDE,(out-t)%STRIDE]
                destination+=np.roll(gram,(-int(out<s),-int(out<t)),axis=(0,1))
    gram=blocks.transpose(1,0,3,2).reshape(ORDER,ORDER)
    diagonals=gram.diagonal()
    single_turn=int(diagonals.argmin())
    single_q=int(diagonals[single_turn])
    assert single_q==phase_score(table,single_turn)>0
    single_recipe=["rotate",single_turn]
    single=assemble(table,single_turn)
    assert single_q==sum(x*x for x in single)
    best_q,best,best_recipe=single_q,single,single_recipe
    baseline=diagonals[:,None]+diagonals
    for sign in (-1,1):
        candidates=baseline+2*sign*gram
        candidates[candidates<=0]=2**63-1
        i,j=map(int,np.unravel_index(candidates.argmin(),candidates.shape))
        q=int(candidates[i,j])
        if q<best_q:
            x,y=assemble(table,i),assemble(table,j)
            best_q,best,best_recipe=q,[a+sign*b for a,b in zip(x,y)],["two rotations",i,sign,j]
            assert best_q==sum(x*x for x in best)>0
    return (single,single_recipe),(best,best_recipe)
