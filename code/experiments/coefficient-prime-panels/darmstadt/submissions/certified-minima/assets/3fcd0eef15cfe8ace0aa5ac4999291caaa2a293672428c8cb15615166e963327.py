"""Independent full-rank physical ball via exact rational LDL interval enumeration."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from time import monotonic, process_time
import json

from flint import fmpq, fmpq_mat, fmpz_mat

HERE=Path(__file__).resolve().parent
EXECUTIONS=('8-15-1703','12-21-1738','16-17-1734','32-51-1710')


def sha(raw):
    return sha256(raw).hexdigest()


def run(case):
    start,wall=process_time(),monotonic()
    r=json.loads((case/'result.json').read_bytes())
    assert r['complete']
    wire=(case/'frame.basis').read_bytes()
    assert sha(wire)==r['full_frame_sha']
    basis=[list(map(int,line.split()))for line in wire.splitlines()]
    mat=fmpz_mat(basis)
    gram=mat*mat.transpose()
    n=len(basis)
    L=[[fmpq(int(i==j))for j in range(n)]for i in range(n)]
    diagonal=[]
    for i in range(n):
        norm=fmpq(int(gram[i,i]))-sum((L[i][k]**2*diagonal[k]for k in range(i)),fmpq(0))
        assert norm>0
        diagonal.append(norm)
        for j in range(i+1,n):
            numerator=fmpq(int(gram[j,i]))-sum((L[j][k]*L[i][k]*diagonal[k]for k in range(i)),fmpq(0))
            L[j][i]=numerator/norm
    matL=fmpq_mat(L)
    assert matL*fmpq_mat([[diagonal[i] if i==j else 0 for j in range(n)]for i in range(n)])*matL.transpose()==gram
    levels=[0]*(n+1)
    physical={}
    zero=0
    tail=[]
    values=[0]*n

    def walk(i,radius):
        nonlocal zero
        levels[i+1]+=1
        if i<0:
            if not tail:
                zero+=1
                return
            z=list(reversed(values[::-1]))
            word=tuple(map(int,(fmpz_mat([z])*mat).entries()))
            q=sum(x*x for x in word)
            assert q==r['cap']-radius and word not in physical
            physical[word]=q
            physical[tuple(-x for x in word)]=q
            return
        shift=sum((L[j][i]*values[j]for j in tail if L[j][i]),fmpq(0))
        w=radius/diagonal[i]
        denominator=int(shift.denominator)
        numerator=int(shift.numerator)
        bound=isqrt(int(w.numerator)*denominator**2//int(w.denominator))
        low=-((bound+numerator)//denominator)
        high=(bound-numerator)//denominator
        if not tail:
            low=max(0,low)
        for value in range(low,high+1):
            values[i]=value
            remainder=radius-diagonal[i]*(value+shift)**2
            assert remainder>=0
            if value:
                tail.append(i)
            walk(i-1,remainder)
            if value:
                tail.pop()
        values[i]=0

    walk(n-1,fmpq(r['cap']))
    assert zero==1
    expect={tuple(g['word']):g['q']for g in r['through']}
    assert physical==expect
    minimum=min(physical.values())
    signed=sorted(list(word)for word,q in physical.items()if q==minimum)
    assert minimum==r['minimum_q'] and signed==[w['word']for w in r['shell']]
    receipt=dict(method='Exact rational physical Gram LDL enumeration, independent of the native lower-form traversal and cursor order',
        input_basis_sha=sha(wire),n=n,cap=r['cap'],minimum_q=minimum,signed_firsts=signed,
        signed_points_through=len(physical),recursion_visits=sum(levels),visits_by_free_dimension=levels,
        positive_factor_checked=True,exact_signed_set_equals_native=True,
        cpu=process_time()-start,wall=monotonic()-wall,
        literal_native_results_sha=sha((case/'result.json').read_bytes()))
    (case/'independent-exact-gram.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(case.name,sum(levels),len(physical),receipt['cpu'],flush=True)

if __name__=='__main__':
    for case in EXECUTIONS:run(HERE/case)
