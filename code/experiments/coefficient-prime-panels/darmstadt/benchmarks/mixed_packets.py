"""Verify a two-generator presentation of a dyadic challenge ideal and reduce one generator modulo the other."""
import argparse
import json
import math
import sys
import time
from pathlib import Path

from flint import fmpz_poly
from dyadic_tower import read_input

X=fmpz_poly([0,1])


def modulus(n):
    return fmpz_poly([1]+[0]*(n-1)+[1])


def field_norm(f,n):
    while n>1:
        n//=2
        a=fmpz_poly(f.coeffs()[::2])
        b=fmpz_poly(f.coeffs()[1::2])
        f=(a*a-X*b*b)%modulus(n)
    return int(f[0])


def adjugate(f,n):
    if n==1:
        return fmpz_poly([1]),int(f[0])
    conjugate=f(-X)
    folded=(f*conjugate)%modulus(n)
    assert not any(folded.coeffs()[1::2])
    child,den=adjugate(fmpz_poly(folded.coeffs()[::2]),n//2)
    adj=(conjugate*child(X*X))%modulus(n)
    assert (f*adj)%modulus(n)==den
    return adj,den


def norm(v):
    return sum(a*a for a in v)


def nearest(num,den):
    return (2*num+den)//(2*den)


def reduce_packet(v,g,rot,adj,den,poly):
    d=len(rot)
    numerators=(fmpz_poly(v)*adj)%poly
    c=[int(numerators[i]) for i in range(d)]
    axis_norm=norm(rot[0])
    assert (fmpz_poly(c)*g)%poly == den*fmpz_poly(v)
    frac=[a%den for a in c]
    mean_numerator=sum(t*(den-t) for t in frac)*axis_norm
    # Greedily fix the independent unbiased floor/ceiling choices. The
    # undetermined contributions have mean zero, so only this square changes.
    choices=[]
    partial=[0]*d
    for j,(row,t) in enumerate(zip(rot,frac)):
        up=2*(sum(a*b for a,b in zip(partial,row))+t*axis_norm)>den*axis_norm
        choices.append(c[j]//den+int(up))
        delta=t-den*int(up)
        partial=[a+delta*b for a,b in zip(partial,row)]
    assert all(a%den==0 for a in partial)
    rounded=[a//den for a in partial]
    assert norm(rounded)*den**2<=mean_numerator
    best=(norm(rounded),choices,rounded)
    coeff=[nearest(a,den) for a in c]
    candidate=(fmpz_poly(v)-g*fmpz_poly(coeff))%poly
    word=[int(candidate[i]) for i in range(d)]
    if norm(word)<best[0]:
        best=(norm(word),coeff,word)
    grade,coords,word=best
    # Six exact sweeps are a bounded improvement to either rounding rule.
    # Each update is an integer multiple of a rotation of the first generator.
    for _ in range(6):
        previous=grade
        for j,row in enumerate(rot):
            dot=sum(a*b for a,b in zip(word,row))
            mult=nearest(dot,axis_norm)
            gain=2*mult*dot-mult*mult*axis_norm
            if gain>0:
                coords[j]+=mult
                word=[a-mult*b for a,b in zip(word,row)]
                grade-=gain
        if grade==previous:
            break
    assert norm(word)==grade and (fmpz_poly(v)-g*fmpz_poly(coords))%poly==fmpz_poly(word)
    return word,coords,mean_numerator


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("record",type=Path,help="JSON with tower_generator and section_generator")
    args=parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    sys.set_int_max_str_digits(0)
    start=time.monotonic()
    n,P,root,sha=read_input(args.instance)
    source=json.loads(args.record.read_text())
    w=source['tower_generator']
    v=list(source['section_generator'])
    assert len(w)==n and 0<len(v)<=n
    v.extend([0]*(n-len(v)))
    powers=[pow(root,j,P) for j in range(n)]
    assert all(sum(a*b for a,b in zip(z,powers))%P==0 for z in (w,v))
    step=math.gcd(n,*(i for i,a in enumerate(w) if a))
    d=n//step
    g=fmpz_poly(w[::step]); poly=modulus(d)
    adj,den=adjugate(g,d)
    assert den>0
    norms=[den**step,field_norm(fmpz_poly(v),n)]
    assert all(h>0 and h%P==0 for h in norms)
    assert math.gcd(*[h//P for h in norms])==1
    rot=[tuple(w[::step])]
    for _ in range(d-1):
        z=rot[-1]
        rot.append((-z[-1],*z[:-1]))
    word=[0]*n;coeff=[0]*n;mean=0
    for j in range(step):
        word[j::step],coeff[j::step],part=reduce_packet(v[j::step],g,rot,adj,den,poly)
        mean+=part
    assert (fmpz_poly(v)-fmpz_poly(coeff)*fmpz_poly(w))%modulus(n)==fmpz_poly(word)
    q=norm(word)
    assert 0<4*q<=n*norm(w) and q*den**2<=mean
    assert sum(a*b for a,b in zip(word,powers))%P==0
    norm_b=field_norm(fmpz_poly(word),n)
    assert norm_b>0 and norm_b%P==0
    cap={512:274772303847,1024:1098602858018}[n]
    # AM-GM: EVERY nonzero integral multiple of each generator exceeds this cap.
    assert all(h*h>cap**n for h in norms+[norm_b])
    output=dict(rank=n,official_sha256=sha,tower_generator=w,section_generator=source['section_generator'],
                second_generator_reduced=word,multiplier=coeff,child_rank=d,first_squared=norm(w),
                initial_second_squared=norm(v),reduced_second_squared=q,unbiased_rounding_bound=mean//den**2,
                original_cofactor_gcd=1,principal_indices_bits=[(h//P).bit_length() for h in norms+[norm_b]],
                individually_excluded_through=cap,elapsed_seconds=time.monotonic()-start)
    for key in ("second_generator_reduced","multiplier","original_cofactor_gcd","reduced_second_squared","principal_indices_bits"):
        if key in source:
            assert source[key]==output[key], key
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
