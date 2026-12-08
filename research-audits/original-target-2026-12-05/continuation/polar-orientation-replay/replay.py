"""Independent direct orbit enumeration and truncated polar group-algebra comparison."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import comb, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = [(2,5,2,2,3),(2,5,2,4,3),(2,5,2,8,10),(4,17,2,3,3),
         (4,17,2,7,5),(8,17,3,2,3),(8,17,3,4,3)]


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def rotate(x):
    return (-x[-1],)+x[:-1]


def divide_pi(f):
    # If f=(1-X)v, f_j=v_j-v_{j-1} (j>0), f_0=v_0+v_{n-1}.
    twice=f[0]-sum(f[1:])
    if twice%2:
        return None
    v=[twice//2]
    for a in f[1:]:
        v.append(v[-1]+a)
    v=tuple(v)
    assert tuple(a-b for a,b in zip(v,rotate(v)))==f
    return v


def orient(word):
    pivot=next(j for j,x in enumerate(word) if any(x))
    x=word[pivot]
    k=min((abs(a)&-abs(a)).bit_length()-1 for a in x if a)
    y=tuple(a//(1<<k) for a in x)
    u=y; s=0
    while (v:=divide_pi(u)) is not None:
        u=v;s+=1
    assert s<len(x)
    # independent valuation from the coefficients of y(1+V) over F2
    direct=next(d for d in range(len(y)) if sum(a*comb(i,d) for i,a in enumerate(y) if i>=d)%2)
    assert direct==s
    return pivot,k,s,(u[0]%4==1),sum(a%2 for a in u)


def weights(h, cap, image):
    if not image:
        return {t:t*t for t in range(-isqrt(cap),isqrt(cap)+1)}
    m=1+h*h; out={}
    for t in range(-isqrt(m*cap),isqrt(m*cap)+1):
        r=(h*t+m//2)%m-m//2
        q,rem=divmod(t*t+r*r,m)
        assert rem==0
        if q<=cap:out[t]=q
    return out


def accepted_ball(n,p,w,h,cap,image):
    alphabet=weights(h,cap,image)
    factors=[1] if image else [1,h]
    coeff=[f*pow(w,i,p)%p for f in factors for i in range(n)]
    accepted={}
    def visit(xs,cost,residue):
        idx=len(xs)
        if idx==len(coeff):
            if residue%p==0:
                accepted[tuple(tuple(xs[k:k+n]) for k in range(0,idx,n))]=cost
            return
        for t,grade in alphabet.items():
            if cost+grade<=cap:
                visit(xs+[t],cost+grade,residue+t*coeff[idx])
    visit([],0,0)
    return accepted


def groups(accepted,n,cap):
    remaining={a for a in accepted if any(any(x) for x in a)}
    exact=Counter(); counts=Counter(); marked=Counter(); first=Counter()
    mult=Counter(); classes=Counter()
    while remaining:
        w=next(iter(remaining));orbit=[];x=w
        for _ in range(2*n):
            orbit.append(x);x=tuple(rotate(part) for part in x)
        assert x==w and len(set(orbit))==2*n and set(orbit)<=remaining
        remaining-=set(orbit)
        tag=[orient(z) for z in orbit]
        assert len({(a,b,c,e) for a,b,c,d,e in tag})==1
        f,k,s,_,odd=tag[0]
        marks=sum(d for _,_,_,d,_ in tag)
        assert marks==odd and marks%2==1
        grade=accepted[w]
        assert all(accepted[z]==grade for z in orbit)
        exact[grade]+=1;marked[grade]+=marks;counts[grade]+=len(orbit)
        first[f]+=1;mult[marks]+=1;classes[f,k,s]+=1
    assert sum(counts.values())+1==len(accepted)
    return {'words_including_zero':len(accepted),'orbits':sum(exact.values()),
            'marked_words':sum(marked.values()),'orbit_count_by_grade':[exact[t] for t in range(cap+1)],
            'mark_count_by_grade':[marked[t] for t in range(cap+1)],
            'orbits_by_first_nonzero_track':dict(sorted(first.items())),
            'orbits_by_mark_multiplicity':dict(sorted(mult.items())),
            'orbits_by_track_k_s':[[*key,num] for key,num in sorted(classes.items())]}


def times(a,b,p,cap):
    out=set()
    for s,r,e in a:
        for t,o,f in b:
            if e+f<=cap:
                key=((s+t)%p,(r+o)%8,e+f)
                if key in out:out.remove(key)
                else:out.add(key)
    return out


def polar(leaves,s,p,cap):
    n=len(leaves)
    if n==1:
        assert s==0
        return leaves[0][1]
    m=n//2; child=[]
    for i in range(m):
        lo=leaves[i];hi=leaves[i+m]
        if s<m:
            child.append(tuple(times(lo[0],hi[a],p,cap)^times(lo[1],hi[1-a],p,cap) for a in (0,1)))
        else:
            child.append(tuple(times(lo[a],hi[a],p,cap) for a in (0,1)))
    return polar(child,s%m,p,cap)


def toggle(a,key):
    if key in a:a.remove(key)
    else:a.add(key)


def recursed_bits(n,p,w,h,cap,image):
    alphabet=weights(h,cap,image); factors=(1,) if image else (1,h)
    total=set(); byclass=[];g=(2,)+(0,)*(n-1);ell=[]
    for s in range(n):
        x=g;row=[]
        for _ in range(n):row.append(x[0]);x=rotate(x)
        ell.append(row)
        g=divide_pi(g);assert g is not None
    for pivot,factor in enumerate(factors):
        later={(0,0,0)}
        for fj in factors[pivot+1:]:
            for i in range(n):
                # Distinct integers can have the same group label and same energy.
                leaf=set()
                for t,e in alphabet.items():toggle(leaf,(fj*t*pow(w,i,p)%p,0,e))
                later=times(later,leaf,p,cap)
        for k in range(max(abs(t) for t in alphabet).bit_length()):
            for s in range(n):
                leaves=[]
                for i,ell_i in enumerate(ell[s]):
                    parts=(set(),set())
                    for t,e in alphabet.items():
                        if t%(1<<k)==0:
                            a=t//(1<<k)
                            toggle(parts[a%2],(t*factor*pow(w,i,p)%p,ell_i*a%8,e))
                    leaves.append(parts)
                branch=times(polar(leaves,s,p,cap),later,p,cap)
                branch_bits={e for col,mark,e in branch if col==0 and mark==2}
                byclass.append((pivot,k,s,branch_bits));total^=branch
    bits=[int((0,2,e) in total) for e in range(cap+1)]
    # Multiplication by the binary product computes the requested prefix coefficient.
    padded=total
    for j in range(cap.bit_length()):
        padded=times(padded,{(0,0,0),(0,0,1<<j)},p,cap)
    prefix=int((0,2,cap) in padded)
    assert prefix==sum(bits)%2
    return bits,prefix,byclass


def run():
    manifest=json.loads((HERE/'manifest.json').read_bytes())
    assert all(digest(HERE/f)==v for f,v in manifest['source_hashes'].items())
    records=[]
    for n,p,w,h,cap in CASES:
        assert pow(w,n,p)==p-1
        rec={'n':n,'prime':p,'root':w,'h':h,'cap':cap,'M':1+h*h}
        for mode,image in [('physical',False),('native',True)]:
            ball=accepted_ball(n,p,w,h,cap,image)
            result=groups(ball,n,cap);bits,prefix,byclass=recursed_bits(n,p,w,h,cap,image)
            direct=defaultdict(set)
            for a,e in ball.items():
                if any(any(x) for x in a):
                    f,k,s,marked,_=orient(a)
                    if marked:toggle(direct[f,k,s],e)
            assert all(direct[f,k,s]==ans for f,k,s,ans in byclass)
            assert bits==[x%2 for x in result['orbit_count_by_grade']]
            assert bits==[x%2 for x in result['mark_count_by_grade']]
            result.update(polar_bits_by_grade=bits,prefix_bit=prefix,polar_classes_checked=len(byclass))
            rec[mode]=result
        if rec['M']>4*cap:
            assert rec['physical']['orbit_count_by_grade']==rec['native']['orbit_count_by_grade']
        records.append(rec)
    stress=[]
    for n,p,m in [(2,5,12),(4,17,8),(8,17,8)]:
        # This is a prescribed native orbit, not a small complete ball.
        w=(p*m,)*n;rot=w;tag=[]
        for _ in range(2*n):tag.append(orient((rot,)));rot=rotate(rot)
        assert rot==w and all(s==n-1 for _,_,s,_,_ in tag)
        assert sum(x[3] for x in tag)%2==1
        stress.append({'n':n,'word':w,'k':tag[0][1],'s':tag[0][2],
                       'pi_valuation':n*tag[0][1]+tag[0][2],'marked_rotations':sum(x[3] for x in tag)})
    assert records[0]['physical']['prefix_bit']==1 and records[0]['native']['prefix_bit']==0
    out={'manifest_sha256':digest(HERE/'manifest.json'),'cases':records,'explicit_high_valuation_orbits':stress}
    (HERE/'result.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':run()
