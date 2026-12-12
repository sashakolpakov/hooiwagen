"""Exact bounded checks for the signed transfer's single-insertion identity."""
import json
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random

ROOT = Path(__file__).resolve().parent


def digit_price(d, h):
    m = 1 + h * h
    remainder = (h*d + m//2) % m - m//2
    return (d*d + remainder*remainder)//m


def ball(dimension, cap, spent=0, prefix=()):
    if not dimension:
        yield spent, prefix
        return
    radius = isqrt(cap-spent)
    for x in range(-radius, radius+1):
        yield from ball(dimension-1,cap,spent+x*x,prefix+(x,))


def reference(n,t,h,cap):
    q=t**n+1
    words={}
    for energy,xy in ball(2*n,cap):
        z=tuple(x+h*y for x,y in zip(xy[:n],xy[n:]))
        if sum(v*t**i for i,v in enumerate(z))%q==0:
            words[z]=min(energy,words.get(z,energy))
    counts=Counter(words.values())
    mask=0
    for e,c in counts.items():
        if e:
            assert c%(2*n)==0
            mask|=((c//(2*n))%2)<<e
    return counts,mask


def polynomial_product(f,g,cap):
    out=0
    while f:
        bit=f&-f
        out^=g<<(bit.bit_length()-1)
        f^=bit
    return out&((1<<(1+cap))-1)


def trace_insertion(n,t,h,cap):
    radius=isqrt((1+h*h)*cap)//(t-1)
    size=radius+1
    def term(i,j):
        cost=digit_price(t*j-i,h)
        return (1<<cost) if cost<=cap else 0
    a=[];b=[]
    for i in range(size):
        a.append([term(i,0)]+[(term(i,j)^term(i,-j)) if i else 0 for j in range(1,size)])
        b.append([0]+[term(i,-j) for j in range(1,size)])
    m=b
    for _ in range(n-1):
        mm=[[0]*size for _ in range(size)]
        for i,k,j in product(range(size),repeat=3):
            if m[i][k] and a[k][j]:
                mm[i][j]^=polynomial_product(m[i][k],a[k][j],cap)
        m=mm
    answer=0
    for i in range(size):
        answer^=m[i][i]
    return answer,size


def cone(n,t,h,cap):
    bound=isqrt((1+h*h)*cap)
    costs={d:digit_price(d,h) for d in range(-bound,bound+1)}
    costs={d:e for d,e in costs.items() if e<=cap}
    reached={(0,0)}
    for i in range(n-1):
        nxt=set()
        for s,b in reached:
            for d,e in costs.items():
                if e+b<=cap:
                    item=(s+t**i*d,b+e)
                    if item in nxt: nxt.remove(item)
                    else: nxt.add(item)
        reached=nxt
    raw=[0,0]
    for d,e in costs.items():
        if d<=0: continue
        top=t**(n-1)*d
        for s,b in reached:
            if e+b>cap: continue
            bit=1<<(e+b)
            if -d<=t*s and s<top and (top-s)%(t**n+1)==0: raw[0]^=bit
            if d<t*s and s<top and (top-s)%(t**n-1)==0: raw[1]^=bit
    return raw,len(reached)


def generic_checks():
    def mul(a,b):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    def power(a,n):
        b=[[int(i==j) for j in range(len(a))] for i in range(len(a))]
        for _ in range(n): b=mul(b,a)
        return b
    def trace(a): return sum(a[i][i] for i in range(len(a)))
    rng=Random(20261205); total=0
    for size in (2,3,4):
        for _ in range(12):
            a,b=([[rng.randrange(-3,4) for i in range(size)] for j in range(size)] for k in range(2))
            e=[[x+2*y for x,y in zip(ra,rb)] for ra,rb in zip(a,b)]
            for n in (2,4,8):
                delta=trace(power(e,n))-trace(power(a,n))
                u=trace(mul(b,power(a,n-1)))
                v=trace(mul(b,power(a,n//2-1)))
                assert delta%(2*n)==0 and (delta//(2*n)-u-v*v)%2==0
                total+=1
    return total


def main():
    protocol=json.loads((ROOT/'protocol.json').read_text())
    output={'generic_checks':generic_checks(),'cases':[]}
    for n,t,h,T in protocol['inputs_n_t_h_T']:
        counts,expected=reference(n,t,h,T)
        values=[]
        for ell in (n,n//2):
            mat,size=trace_insertion(ell,t,h,T)
            pieces,peak=cone(ell,t,h,T)
            assert (pieces[0]^pieces[1])==mat
            values.append({'ell':ell,'trace':mat,'cones':pieces,'residue_grade_pairs':peak})
        h1,h2=[v['trace'] for v in values]
        pred=h1^polynomial_product(h2,h2,T)
        assert pred==expected
        prefix=[(pred&((1<<(k+1))-1)).bit_count()%2 for k in range(T+1)]
        assert prefix==[sum(v for e,v in counts.items() if 0<e<=k)//(2*n)%2 for k in range(T+1)]
        output['cases'].append({'n':n,'t':t,'h':h,'T':T,'states':size,'native_grade_counts':dict(counts),'prefix_bits':prefix,'traces':values})
    (ROOT/'results.json').write_text(json.dumps(output,indent=2)+'\n')
    print(output['generic_checks'],'generic identities;',len(output['cases']),'complete native balls')
if __name__=='__main__': main()
