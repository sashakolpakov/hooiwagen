"""Compare one-row prefix propagation with a saturated native tie span.

No suffix word or minimizing prefix is supplied. The last enumeration audits
the original ball after all cuts and physical reads have taken place.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd

import numpy as np
from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball, matrix
from native_full_lane_join import lll_basis, matmul, transpose
from native_zero_mixture import integer_rows, moves_from_rows


def add(a, b):
    return tuple(i+j for i,j in zip(a,b))


def dot(a, b):
    return sum(i*j for i,j in zip(a,b))


def reduce_equations(rows):
    if not rows:
        return ()
    reduced, rank = fmpq_mat([[str(j) for j in r] for r in rows]).rref()
    ans = tuple(tuple(Q(str(x)) for x in r) for r in reduced.tolist()[:rank])
    return ((0,0,1),) if any(r[:2] == (0,0) for r in ans) else ans


def pair_catalog(shifts, normals, energies, k):
    by_direction = defaultdict(list)
    for v,n,c in zip(shifts,normals,energies):
        b=n[k:]
        t=gcd(*b)
        if not t:
            continue
        if next(i for i in b if i) < 0:
            t=-t
        by_direction[tuple(i//t for i in b)].append((t,v,n[:k],c))
    catalog=[]
    for key,items in by_direction.items():
        for t,v,n,c in (i for i in items if i[0]>0):
            for u,w,m,a in (i for i in items if i[0]<0):
                guard=tuple(t*j-u*i for i,j in zip(n,m))
                if any(guard):
                    catalog.append((key,v,w,t,n,c,(*guard,t*a-u*c)))
    return catalog


def kernel(rows, width):
    if not rows:
        return [tuple(int(i==j) for j in range(width)) for i in range(width)]
    h, trans=fmpz_mat(rows).transpose().hnf(transform=True)
    return [tuple(map(int,row)) for row,r in zip(trans.tolist(),h.tolist()) if not any(r)]


def saturate_ties(v,w,gram,work):
    """Return the candidate projection and ties, with None denoting a strict improvement."""
    gens=fmpq_mat([v,w])
    if gens.rank()==1:
        gens=fmpq_mat([v])
    d=gens*gram*gens.transpose()
    p=-(fmpq_mat([[d[i,i] for i in range(d.nrows())]])*d.inv()*gens)/2
    original=fmpq_mat([v,w])
    pair_gram=original*gram*original.transpose()
    pair_values=2*p*gram*original.transpose()
    assert all(pair_values[0,i]==-pair_gram[i,i] for i in range(2))
    n=gram.nrows()
    S=fmpq_mat(kernel(kernel([v,w],n),n))
    gs=S*gram*S.transpose()
    target=-p*gram*S.transpose()*gs.inv()
    cap=(p*gram*p.transpose())[0,0]
    pts,nodes=ball(matrix(gs),tuple(Q(str(i)) for i in target.tolist()[0]),Q(str(cap)))
    work['span CVPs']+=1
    work['span enumeration nodes']+=nodes
    targetq=target.tolist()[0]
    offsets=[]
    for z in pts:
        delta=fmpq_mat([[i-j for i,j in zip(z,targetq)]])
        if (delta*gs*delta.transpose())[0,0]<cap:
            return p,None
        offsets.append(integer_rows(fmpq_mat([z])*S)[0])
    assert len(offsets)<=2**S.nrows()
    return p,offsets


def line_read(x,eq,offsets,shifts,normals,energies,k,work):
    """Intersect affine comparisons on an original line, with no child-prefix lookup."""
    a,b,c=eq
    origin=(-Q(c,a),0) if a else (0,-Q(c,b))
    direction=(-b,a)
    lo=hi=None
    slopes=[dot(n[k:],direction) for n in normals]
    bases=[d+dot(n[:k],x)+dot(n[k:],origin) for n,d in zip(normals,energies)]
    for s in offsets:
        sx=add(x,s[:k])
        for w,n,base,sl in zip(shifts,normals,bases,slopes):
            if not any(add(sx,w[:k])):
                continue
            work['line comparisons']+=1
            c0=base+dot(n,s)
            if not sl:
                if c0<0: return 'empty',None
            elif sl>0:
                t=-Q(c0,sl)
                lo=t if lo is None else max(t,lo)
            else:
                t=-Q(c0,sl)
                hi=t if hi is None else min(t,hi)
            if lo is not None and hi is not None and lo>hi:
                return 'empty',None
    if lo is None or hi is None or lo<hi:
        return 'line',None
    return 'point',tuple(o+lo*d for o,d in zip(origin,direction))


def run():
    n,p,omega,k=8,113,35,6
    base=native_basis(n,p,omega)
    basis=fmpz_mat(matmul(transpose(lll_basis(matmul(base,transpose(base)))),base))
    rows=integer_rows(basis)
    gram=fmpq_mat(basis*basis.transpose())
    cap=min(map(energy,rows))
    raw=moves_from_rows(rows,True,cap,True,True)
    shift_matrix=fmpq_mat(raw)*fmpq_mat(basis).inv()
    assert all(a.denominator==1 for row in shift_matrix.tolist() for a in row)
    shifts=integer_rows(shift_matrix)
    normals=integer_rows(2*fmpz_mat(raw)*basis.transpose())
    energies=list(map(energy,raw))
    g=gram.tolist()
    left=fmpq_mat([r[:k] for r in g[:k]])
    cross=fmpq_mat([r[k:] for r in g[:k]])
    right=fmpq_mat([r[k:] for r in g[k:]])
    prefixes,root_nodes=ball(matrix(left-cross*right.inv()*cross.transpose()),(0,)*k,Q(cap))
    catalog=pair_catalog(shifts,normals,energies,k)
    guards=np.array([row[-1] for row in catalog],dtype=np.int64)
    work=Counter()
    local={}
    edges={}
    for x in prefixes:
        work['pair guards evaluated']+=len(catalog)
        for i in np.flatnonzero(guards@np.array([*x,1])==0):
            key,v,w,t,nn,c,_=catalog[i]
            if not any(add(x,v[:k])) or not any(add(x,w[:k])):
                continue
            local[x]=(*key,Q(c+dot(nn,x),t))
            edges[x]=[v,w]
            break
    # Control A. Every address can supply at most one rank-one equality.
    fields={x:reduce_equations([local[x]]) if x in local else () for x in prefixes}
    while True:
        nex={}
        for x,eq in fields.items():
            rr=list(eq)
            for v in edges.get(x,[]):
                dest=add(x,v[:k])
                for a,b,c in fields.get(dest,((0,0,1),)):
                    rr.append((a,b,c+a*v[k]+b*v[k+1]))
            nex[x]=reduce_equations(rr)
        work['graph passes']+=1
        if nex==fields: break
        fields=nex
    def verify(x,y):
        if y is None or any(Q(j).denominator!=1 for j in y): return None
        z=tuple(map(int,(*x,*y)))
        word=tuple(dot(z,c) for c in zip(*rows))
        assert evaluate(word,omega,p)==0
        return word if any(word) and energy(word)<=cap else None
    graph_hits={}
    for x,eq in fields.items():
        if len(eq)==2:
            row0,row1=eq
            assert row0[:2]==(1,0) and row1[:2]==(0,1)
            word=verify(x,(-row0[2],-row1[2]))
            if word: graph_hits[x]=word
    # Control B. Every root is processed in isolation. Consequences at moved
    # endpoints use the ambient translation bank and never read fields[dest].
    span_hits={}
    whole={}
    pure_projection_hits=set()
    zero=(0,)*n
    for x,eq in local.items():
        v,w=edges[x]
        proj,offsets=saturate_ties(v,w,gram,work)
        prows=tuple(Q(str(a)) for a in proj.tolist()[0])
        if prows[:k]==x:
            word=verify(x,prows[k:])
            if word: pure_projection_hits.add(word)
        if offsets is None: continue
        for level in sorted(set(energies)):
            if level%2: continue
            bank=[i for i,e in enumerate(energies) if e==level]
            data=([shifts[i] for i in bank],[normals[i] for i in bank],[energies[i] for i in bank])
            root_only,_=line_read(x,eq,[zero],*data,k,work)
            full,y=line_read(x,eq,offsets,*data,k,work)
            whole[x,level]=(root_only,full,len(offsets))
            word=verify(x,y)
            if word: span_hits[x,level]=word
    # Independent whole-lattice audit only after both types of physical read.
    abc,audit_nodes=ball(matrix(gram),(0,)*n,Q(cap))
    original={z:tuple(dot(z,c) for c in zip(*rows)) for z in abc if any(z)}
    mu=min(map(energy,original.values()))
    wins={z[:k] for z,f in original.items() if energy(f)==mu}
    assert all(fields[x]!=((0,0,1),) for x in wins)
    for z,f in original.items():
        if energy(f)!=mu: continue
        x=z[:k]
        assert all(a*z[k]+b*z[k+1]+c==0 for a,b,c in fields[x])
        assert all(state[1]!='empty' for (prefix,_),state in whole.items() if prefix==x)
    gains=[(key,whole[key][2],w) for key,w in span_hits.items() if whole[key][0]=='line']
    counts=lambda records:dict(Counter(records))
    assert graph_hits and gains, 'Both propagation controls should produce a verified physical hit'
    print('input, incumbent, moves, pair guards', (n,p,omega),cap,len(raw),len(catalog))
    print('prefixes, projection nodes, locally ranked',len(prefixes),root_nodes,len(local))
    print('closed empty, open rank 0,1,2', *(sum(eq==((0,0,1),) if d<0 else len(eq)==d and eq!=((0,0,1),)
                                  for eq in fields.values()) for d in (-1,0,1,2)))
    print('graph reads passing cap, occupied full-rank prefixes',len(graph_hits),len(wins & graph_hits.keys()))
    print('one-address span transitions',counts((a,b) for a,b,_ in whole.values()))
    print('span reads, strict gains over same bank at root, projection candidates',len(span_hits),len(gains),len(pure_projection_hits))
    if gains: print('first strict gain (prefix, tied offsets, physical hit)',gains[0])
    print('work',dict(work))
    print('audit nodes, words, min, min words, occupied prefixes',audit_nodes,len(original),mu,
          sum(energy(w)==mu for w in original.values()),len(wins))


if __name__=='__main__':
    run()
