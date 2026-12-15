"""Price classes of a full dyadic ideal using a minimal number of scalar coefficients."""
import argparse
import json
import math
import random
import sys
from pathlib import Path

from flint import fmpz_mat, fmpz_poly

from dyadic_tower import read_input
from mixed_packets import adjugate, modulus


def fraction_coordinates(v,adj,phi,s):
    d=phi.degree()
    result=[0]*(s*d)
    for j in range(s):
        part=(fmpz_poly(v[j::s])*adj)%phi
        result[j::s]=[int(part[i]) for i in range(d)]
    return result


def rotated_entry(v,i,j):
    return v[i-j] if i>=j else -v[len(v)+i-j]


def center(x,D):
    r=x%D
    return r-D if 2*r>D else r


def decode(k,h,D,g,phi,s):
    n=len(h)
    numerator=[center(sum(c*rotated_entry(h,i,j) for j,c in enumerate(k)),D) for i in range(n)]
    word=[0]*n
    for j in range(s):
        part=(fmpz_poly(numerator[j::s])*g)%phi
        assert all(x%D==0 for x in part)
        word[j::s]=[int(part[i])//D for i in range(n//s)]
    return word


def gs_floor(rows):
    A=fmpz_mat(rows)
    R,T=A.lll(transform=True)
    assert T*A==R and abs(T.det())==1
    G=(R*R.transpose()).tolist()
    previous=1;floors=[]
    for i in range(1,len(G)+1):
        det=int(fmpz_mat([row[:i] for row in G[:i]]).det())
        assert det>0
        floors.append((det+previous-1)//previous)
        previous=det
    return min(floors)


def height_test(n,s,h,D,E):
    # Certify the entire centered coefficient box with one lattice of rank s+32.
    M=1<<384
    channels=random.Random(n).sample(range(n),32)
    base=(M*E+D-1)//D
    trial=1<<(80 if n==512 else 160)
    scale=max(1,(base+s*trial//2)//trial)
    rows=[]
    for j in range(s):
        rounded=[((2*M*rotated_entry(h,i,j)+D)//(2*D))%M for i in channels]
        rows.append([scale*int(i==j) for i in range(s)]+rounded)
    rows.extend([[0]*s+[M*int(i==j) for j in range(len(channels))] for i in range(len(channels))])
    lower=gs_floor(rows)
    def budget(k):
        return s*(scale*k)**2+len(channels)*(base+(s*k+1)//2)**2
    lo,hi=0,D
    assert budget(lo)<lower<=budget(hi)
    while hi-lo>1:
        mid=(lo+hi)//2
        if budget(mid)<lower:
            lo=mid
        else:
            hi=mid
    return dict(grid_bits=384,channels=channels,scale=scale,auxiliary_squared_lower=lower,
                largest_excluded_box_radius=lo,excluded_through_power_of_two=lo.bit_length()-1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("generators",type=Path)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--coefficients",nargs="+",type=int,help="decode one address in the original metric")
    mode.add_argument("--word",type=Path,help="encode a stored signed vector and check its centered representative")
    args=parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    sys.set_int_max_str_digits(0)
    n,P,root,sha=read_input(args.instance)
    rec=json.loads(args.generators.read_text())
    w=rec['tower_generator'];v=rec['second_generator_reduced']
    assert n==rec['rank']==len(w)==len(v) and sha==rec['official_sha256']
    s=n//rec['child_rank'];d=n//s
    assert s*d==n and all(not x or i%s==0 for i,x in enumerate(w))
    powers=[pow(root,i,P) for i in range(n)]
    assert all(sum(x*y for x,y in zip(word,powers))%P==0 for word in (w,v))
    g=fmpz_poly(w[::s]);phi=modulus(d);X=fmpz_poly([0,1])
    adj,D=adjugate(g,d)
    assert D>P and D%P==0 and math.gcd(D,int(adj[0]))==1
    beta=(int(((X*adj)%phi)[0])*pow(int(adj[0]),-1,D))%D
    assert all(x%D==0 for x in ((X-beta)*adj)%phi)
    assert pow(beta,d,D)==D-1 and beta%P==pow(root,s,P)
    h=fraction_coordinates(v,adj,phi,s)
    heads=fmpz_mat([[D*int(i==j) for i in range(s)] for j in range(s)]+
                   [[rotated_entry(h,i,j)%D for i in range(s)] for j in range(s)])
    if args.word:
        echelon,transform=heads.hnf(transform=True)
        assert transform*heads==echelon
    else:
        echelon=heads.hnf()
    head=fmpz_mat(echelon.tolist()[:s])
    assert abs(head.det())==P and all(not any(row) for row in echelon.tolist()[s:])
    # The projected subgroup has order D^s/P, already equal to the full quotient.
    quotient=D**s//P
    assert D**(s-1)<quotient
    cap=rec['individually_excluded_through']
    dual_norm=sum(int(a)**2 for a in adj.coeffs())
    E=math.isqrt(cap*dual_norm)
    assert 2*E<D and cap**(n//2)<n**n*P<(cap+1)**(n//2)
    record=dict(rank=n,official_sha256=sha,scalar_coordinates=s,coefficient_modulus_bits=D.bit_length(),
                quotient_order_bits=quotient.bit_length(),exact_squared_decoding_radius=(D*D-1)//(4*dual_norm),
                approx_squared_cap=cap,minimum_number_of_generators=s)
    if args.coefficients or args.word:
        if args.word:
            raw=json.loads(args.word.read_text())
            word=raw if isinstance(raw,list) else raw['best_word']
            assert len(word)==n and sum(x*y for x,y in zip(word,powers))%P==0
            normalized=fraction_coordinates(word,adj,phi,s)
            target=fmpz_mat(s,1,[x%D for x in normalized[:s]])
            combination=head.transpose().solve(target)
            assert all(v.q==1 for v in combination)
            k=[center(sum(int(combination[i,0])*int(transform[i,s+j]) for i in range(s)),D) for j in range(s)]
            assert all((normalized[i]-sum(a*rotated_entry(h,i,j) for j,a in enumerate(k)))%D==0 for i in range(n))
        else:
            k=args.coefficients
        assert len(k)==s
        candidate=decode(k,h,D,g,phi,s)
        assert sum(x*y for x,y in zip(candidate,powers))%P==0
        grade=sum(x*x for x in candidate)
        record.update(coefficients=k,decoded_word=candidate,squared_grade=grade,qualifies=0<grade<=cap)
        if args.word:
            record['recovers_input']=candidate==word
            record['source_squared_grade']=sum(x*x for x in word)
            if record['source_squared_grade']<=record['exact_squared_decoding_radius']:
                assert record['recovers_input']
    else:
        record.update(height_test(n,s,h,D,E))
        # Norm integrality gives lambda^2>=P^(2/n)>10^6. Distinct cap
        # words occupy distinct wR classes. Bound the fraction of occupied
        # classes by packing disjoint half-minimum balls.
        L=10**6
        assert P**2>L**n and D**(2*s)>(4*cap)**n
        ratio=math.isqrt((4*cap)//L)
        if L*ratio**2<4*cap:
            ratio+=1
        volume_bound=(1+ratio)**n
        saving=(quotient//volume_bound).bit_length()-1
        assert volume_bound*2**saving<quotient
        record['uniform_success_probability_below_inverse_power_of_two']=saving
    print(json.dumps(record,indent=2))


if __name__=="__main__":
    main()
