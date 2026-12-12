"""Exact complex-monomial Wick contraction and global ball transfer."""
import hashlib,json,sys,time
from collections import Counter
from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
from record_io import write
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
COUNTS=Counter();MAX_BITS=0
def observe(x):
    global MAX_BITS
    MAX_BITS=max(MAX_BITS,abs(x.numerator).bit_length(),x.denominator.bit_length())
def multiply(a,b):
    out={}
    for e,c in a.items():
        for f,d in b.items():
            COUNTS['monomial_product_attempts']+=1;k=tuple(x+y for x,y in zip(e,f));out[k]=out.get(k,F(0))+c*d;observe(out[k])
    return {e:c for e,c in out.items() if c}
def power(a,k):
    out={(0,)*len(next(iter(a))):F(1)}
    for _ in range(k):out=multiply(out,a)
    return out
def conjugate(a,r):return {e[r:]+e[:r]:c for e,c in a.items()}
def wick(a,r):
    out={}
    for e,c in a.items():
        COUNTS['wick_terms']+=1
        if e[:r]!=e[r:]:COUNTS['wick_zero_terms']+=1;continue
        k=sum(e[:r]);value=c
        for j in e[:r]:value*=factorial(j);COUNTS['factorial_multiplications']+=1
        out[(k,)]=out.get((k,),F(0))+value;observe(out[(k,)])
    return {e:c for e,c in out.items() if c}
def ball(a,r,b):
    result=F(0)
    for (k,),c in a.items():
        COUNTS['ball_transfer_terms']+=1;result+=c*b**k*F(factorial(r),factorial(r+k));observe(result)
    return result
def encode(a):return [[list(e),str(c)] for e,c in sorted(a.items())]
def decode(a):return {tuple(e):F(c) for e,c in a}
def tensor_copy(a):
    out={}
    for (u,v),c in a.items():
        for (w,t),d in a.items():out[(u,w,v,t)]=c*d;COUNTS['tensor_product_terms']+=1
    return out
def main():
    started=time.perf_counter();panelpath=HERE/'panel.json';panel=json.loads(panelpath.read_text());cases=[]
    def checkpoint():write(HERE/'run/partial.json',dict(status='PARTIAL',cases=cases,counts=dict(COUNTS),max_observed_rational_bits=MAX_BITS,seconds=time.perf_counter()-started),exclusive=False)
    for case in panel['cases'][:2]:
        f=decode(case['local_polynomial']);local=wick(multiply(f,conjugate(f,1)),1)
        norm=power(local,2);product=tensor_copy(f);literal=wick(multiply(product,conjugate(product,2)),2);assert norm==literal
        value=ball(norm,2,2)
        cases.append(dict(id=case['id'],local_moment=encode(local),relative_norm_moment=encode(norm),literal_product=encode(product),literal_moment=encode(literal),mean=str(value)))
        checkpoint()
    q={(1,0,1,0):F(1),(0,1,0,1):F(1)};zero=(0,0,0,0)
    left=dict(q);left[zero]=F(-1);right=dict(q);right[zero]=F(-3)
    p={e:c/8 for e,c in multiply(left,right).items()};powers=[];base=None
    third=dict(id=panel['cases'][2]['id'],polynomial=encode(p),powers=powers,primitive_divisor=8,
               sharp_witness=[2,1,0,0],witness_energy=5,witness_value='1');cases.append(third)
    for d in panel['cases'][2]['powers']:
        polynomial=power(p,2*d);a=wick(polynomial,2);mean=ball(a,2,3);t=4*d;dimension=comb(6+t,t)-comb(4+t,t-2);value=dimension*mean
        if d==1:base=value
        powers.append(dict(d=d,T=t,polynomial=encode(polynomial),moment=encode(a),mean=str(mean),M=dimension,F=str(value),passes=value<1,inherited_power=str(base**d)))
        checkpoint()
    f=decode(panel['cases'][3]['local_polynomial']);a=wick(multiply(f,conjugate(f,1)),1)
    cases.append(dict(id=panel['cases'][3]['id'],moment=encode(a),ball_mean=str(ball(a,1,1)),sphere_mean='0',
                      local_A1=[[0,1],[1,0]],negative_vector=[1,-1],negative_value=-2))
    checkpoint()
    result=dict(status='PASS',panel_sha256=hashlib.sha256(panelpath.read_bytes()).hexdigest(),cases=cases,
                counts=dict(COUNTS),max_observed_rational_bits=MAX_BITS,seconds=time.perf_counter()-started)
    write(HERE/'run/results.json',result)
if __name__=='__main__':main()
