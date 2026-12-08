"""Exact fixed-menu reproduction for protocol.md. Writes progress after each case."""
from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import floor, gcd, isqrt, lcm, prod
from pathlib import Path
import hashlib
import json
import platform
import sys
import time

import sympy as sp

ROOT = Path(__file__).resolve().parent
METRICS = [(1, 0), (2, 1), (3, 2), (5, 3), (7, 4), (10, 7), (17, 12),
           (3, -2), (10, -7), (17, -12)]
PROTOCOL = '260e485500199dbde95f2e1fe635c6a86264aa5e3e918818400750ad6a9eba6a'
D = 4
J = sp.zeros(D)
for i in range(D-1):
    J[i+1, i] = 1
J[0, D-1] = -1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mt(A):
    return [[int(e) for e in row] for row in A.tolist()]


def rotate(x):
    return (-x[3], x[0], x[1], x[2])


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def apply(A,x):
    return tuple(dot(row,x) for row in A)


def frac_sqrt_floor(r):
    return isqrt(int(r.p)//int(r.q))


def acquire_compiler(G,B,record):
    lower, dd = G.inv().LDLdecomposition(hermitian=False)
    scale = 8
    while scale <= 65536:
        M = sp.zeros(D,D+1)
        v = [1]
        for i in range(D):
            for j in range(i+1):
                x = lower[i,j]*scale
                M[i,j] = sp.sign(x)*frac_sqrt_floor(x*x*dd[j,j])
            M[i,i+1] = 1
            v.append(-sum(int(M[i,j])*v[j] for j in range(i+1)))
        pinv = M.T*(M*M.T).inv()
        maxrow = max((pinv*G.inv()*pinv.T).diagonal())*B
        growth = all(abs(y)>=2*abs(x) for x,y in zip(v,v[1:]))
        record.append(dict(T=scale,max_squared=str(maxrow),growth=growth))
        if maxrow*64 <= 1 and growth:
            assert M*sp.Matrix(v) == sp.zeros(D,1)
            S = sp.zeros(1,D).col_join(M[:,1:].inv())
            assert M*S == sp.eye(D) and all(e.is_Integer for e in S)
            return mt(M),v,mt(S)
        scale *= 2
    return None


def timed_limit(deadline):
    if time.monotonic() >= deadline:
        raise TimeoutError


def scan(case, deadline):
    a,b,B = case['a'],case['b'],case['B']
    G = a*sp.eye(D)+b*(J+J.T)
    gram = mt(G)
    case['G'] = gram
    case['J'] = mt(J)
    case['scales'] = []
    data = acquire_compiler(G,B,case['scales'])
    if data is None:
        case['status']='no_valid_scale'
        return
    M,v,S = data
    case.update(M=M,v=v)
    def energy(x):
        return a*dot(x,x)+2*b*dot(x,rotate(x))
    bounds = [frac_sqrt_floor(B*r) for r in G.inv().diagonal()]
    ranges = [range(-k,k+1) for k in bounds]
    case['source_box_size'] = prod(map(len,ranges))
    case['source_box_checked'] = 0
    words=[]
    for i,w in enumerate(product(*ranges)):
        if i%2048==0:
            timed_limit(deadline)
        case['source_box_checked']+=1
        q=energy(w)
        if 0 < q <= B:
            words.append((q,w))
    words.sort()
    case['affordable_nonzero_by_energy']=dict(sorted(Counter(q for q,_ in words).items()))
    f = [abs(x) for x in v]
    den=lcm(*(2*k for k in f))
    widths=[den//(2*k) for k in f]
    # Scaled center of t-band for each lifted integer coefficient.
    center_matrix=[[s*(den//v[i]) for s in row] for i,row in enumerate(S)]
    maskset=set()
    for mask in range(1,1<<(D+1)):
        d=reduce(gcd,(f[i] for i in range(D+1) if mask>>i&1))
        maskset.add(tuple(i for i,fi in enumerate(f) if fi%d==0 and (fi//d)%2))
    case['grid_denominator']=den
    case['wall_types']=[]
    types=[]
    for mask in sorted(maskset):
        g=tuple(sum((1 if v[i]>0 else -1)*M[j][i] for i in mask) for j in range(D))
        r=g
        cols=[]
        for _ in range(D):
            cols.append(r)
            r=rotate(r)
        C=sp.Matrix(cols).T
        determinant=int((C.T*G*C).det())
        eligible=4**D*determinant >= (9*B)**D and determinant>0
        note=dict(mask=list(mask),g=g,det_gram=determinant,index=abs(int(C.det())),
                  eligible=eligible,counts=Counter())
        case['wall_types'].append(note)
        if eligible:
            types.append((mask,g,mt(C),note))
    us=sorted((dot(u,u),u) for u in product(range(-2,3),repeat=D) if 1<=dot(u,u)<=4)
    case['coefficient_proposals_per_word_type']=len(us)
    case['total_possible_proposals']=len(words)*len(types)*len(us)
    for mask,g,C,note in types:
        tests=[]
        for _,u in us:
            jump=apply(C,u)
            tests.append((u,jump,apply(center_matrix,jump)))
        count=note['counts']
        for q,w in words:
            timed_limit(deadline)
            base=apply(center_matrix,w)
            for u,jump,offset in tests:
                count['proposed']+=1
                center=tuple(x+y for x,y in zip(base,offset))
                left=max(x-r for x,r in zip(center,widths))
                right=min(x+r for x,r in zip(center,widths))
                if left>=right:
                    count['empty_strict_cell']+=1
                    continue
                y=tuple(x+y for x,y in zip(w,jump))
                if energy(y)<=B:
                    count['affordable_state']+=1
                    continue
                saw=False
                for side,edge in ((-1,left),(1,right)):
                    actual=tuple(i for i in range(D+1) if abs(edge-center[i])==widths[i])
                    if actual!=mask:
                        continue
                    saw=True
                    other=tuple(x+side*h for x,h in zip(y,g))
                    if energy(other)<=B:
                        continue
                    wall=F(edge,den)%1
                    eps=F(1,8*max(f)**2)
                    samples=(wall-eps/2,wall+eps/2)
                    raw=[apply(M,tuple(floor(t*k+F(1,2)) for k in v)) for t in samples]
                    assert raw == ([other,y] if side==-1 else [y,other])
                    assert all(2*t*k % 2 != 1 for t in samples for k in v)
                    assert energy(w)==q and 0<q<=B
                    assert y==tuple(w[i]+dot(C[i],u) for i in range(D))
                    count['success']+=1
                    case['witness']=dict(w=w,w_energy=q,actual_source_minimum=words[0][0],
                        u=u,y=y,other=other,wall=str(wall),g=g,C=C,
                        interval=[str(wall-eps),str(wall+eps)],strict_states=raw,
                        strict_energies=[energy(z) for z in raw],det_gram=note['det_gram'])
                    case['status']='witness'
                    return
                count['matching_wall_with_affordable_neighbor' if saw else 'both_walls_different']+=1
    case['status']='decline_in_menu'


def main():
    assert sha(ROOT/'protocol.md')==PROTOCOL
    start=time.monotonic()
    out=dict(protocol_sha256=PROTOCOL,source_sha256=sha(Path(__file__)),
        environment=dict(python=sys.version,platform=platform.platform(),sympy=sp.__version__),
        cases=[])
    for a,b in METRICS:
        for B in (a,1):
            case=dict(a=a,b=b,B=B)
            out['cases'].append(case)
            begin=time.monotonic()
            if begin-start>=60:
                case['status']='unstarted'
            else:
                try:
                    scan(case,min(start+60,begin+60))
                except TimeoutError:
                    case['status']='timeout'
                except Exception as exc:
                    case['status']='error'
                    case['error']=repr(exc)
            case['elapsed_seconds']=round(time.monotonic()-begin,5)
            out['elapsed_seconds']=round(time.monotonic()-start,5)
            (ROOT/'results.json').write_text(json.dumps(out,indent=2)+'\n')
            print(a,b,B,case['status'],case['elapsed_seconds'],flush=True)


if __name__=='__main__':
    main()
