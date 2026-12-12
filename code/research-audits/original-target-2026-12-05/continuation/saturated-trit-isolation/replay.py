"""Frozen finite checks of saturated residue labels and trit-modified scalar prices."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import json
P=Path(__file__).resolve().parent
TAG='saturated-trit-isolation-replay-2026-12-05-v1'

def digest(p):return sha256(p.read_bytes()).hexdigest()
def write(p,data):p.write_text(json.dumps(data,indent=2)+'\n')
def sq(v):return sum(x*x for x in v)
def trits(v):return tuple(x%3 for x in v)
def rotate(x):return (-x[-1],)+x[:-1]
def orbit(v):
    a=v;result=[]
    for _ in range(2*len(v)):result.append(a);a=rotate(a)
    assert a==v and len(set(result))==len(result)
    return result
def conj(v):return (v[0],)+tuple(-a for a in reversed(v[1:]))
def weights(name,N,seed):
    m=6*N;limit=(1<<256)//m*m;out=[]
    for i in range(N):
        line=[]
        for a in range(3):
            j=0
            while True:
                key=f'{TAG}/{name}/{seed}/{i}/{a}/{j}'.encode()
                v=int.from_bytes(sha256(key).digest(),'big')
                if v<limit:line.append(1+v%m);break
                j+=1
        out.append(line)
    return out
def score(w,x):return sum(row[a%3] for row,a in zip(w,x,strict=True))
def embed(u):return u+tuple(3*a for a in u)+tuple(2*a for a in u)+tuple(2*a for a in u)
def sample_shell(name,words,N,mode,n=None):
    labels={trits(x) for x in words}
    rows=[];hist=Counter();pure=Counter()
    if mode=='embedded':
        higher=[]
        for i,j in combinations(range(n),2):
            for a,b in product((-1,1),repeat=2):
                u=[0]*n;u[i]=a;u[j]=b;higher.append(embed(tuple(u)))
        assert all(sq(w)==36 for w in higher)
    for seed in range(256):
        ww=weights(name,N,seed);scores=[score(ww,x) for x in words]
        assert all(N<=z<=6*N*N for z in scores)
        best=min(scores);ties=[i for i,q in enumerate(scores) if q==best];hist[len(ties)]+=1
        record={'seed':seed,'minimum_score':best,'tied_word_indices':ties}
        if mode=='embedded':
            A=6*N*N+1;combined=[A*sq(v)+s for v,s in zip(words,scores)]
            assert min(combined)==18*A+best
            assert all(min(combined)<A*sq(v)+score(ww,v) for v in higher)
            source_scores={score(ww[:n],tuple(3*t for t in v[:n])) for v in words}
            assert len(source_scores)==1;pure[len(words)]+=1
            record['lexicographic_minimum']=min(combined)
        rows.append(record)
    return {'id':name,'dimension':N,'word_count':len(words),'distinct_trit_labels':len(labels),
            'base_energy':sq(words[0]),'degree':n,'A':6*N*N+1,
            'unique_trials':hist[1],'tie_multiplicities':dict(sorted(hist.items())),
            'untreated_source_tie_histogram':dict(pure),'words':words,'trials':rows}

def local(v,w,A):
    best=None;ties=set();compatible=0
    for a,b in product(range(3),repeat=2):
        if (v-a-7*b)%3:continue
        compatible+=1
        # y=b+3k; minimize convex quadratic at k=(7v-50b)/150.
        k,r=divmod(7*v-50*b,150)
        for j in {k,k+int(r!=0)}:
            y=b+3*j;x=v-7*y
            assert x%3==a and y%3==b and x+7*y==v
            val=A*(x*x+y*y)+w[0][a]+w[1][b]
            if best is None or val<best:best=val;ties.clear()
            if val==best:ties.add((x,y))
    assert compatible==3
    return best,ties

def local_test():
    cases=[];stats=Counter()
    for label,w in [('flat',[[1]*3,[1]*3])]+[(str(k),weights('local',2,k)) for k in range(16)]:
        A=25;assert max(w[0])+max(w[1])<A
        for v in range(-96,97):
            price,win=local(v,w,A)
            cost_at_zero_y=A*v*v+score(w,(v,0))
            radius=isqrt(cost_at_zero_y//A)
            source=[]
            for y in range(-radius,radius+1):
                x=v-7*y;source.append((x,y))
            qvalues=[A*sq(u)+score(w,u) for u in source];best=min(qvalues)
            oracle={p for p,q in zip(source,qvalues) if q==best}
            ordinary=min(map(sq,source))
            assert price==best and win==oracle and all(sq(p)==ordinary for p in win)
            oth=sum(sq(p)==ordinary for p in source)
            stats['direct_lifts']+=len(source)
            stats['trit_residue_pairs']+=9;stats['compatible_residue_pairs']+=3
            stats['checks']+=1
            stats['ordinary_ties']+=oth>1;stats['weighted_ties']+=len(win)>1
            stats['resolved_ordinary_ties']+=oth>1 and len(win)==1
            if oth>1:
                cases.append({'assignment':label,'v':v,'price':price,'ordinary':ordinary,'winners':sorted(win)})
    return {'summary':dict(stats),'ordinary_tie_cases':cases}

def run():
    manifest=json.loads((P/'manifest.json').read_bytes())
    for f,h in manifest['source_hashes'].items():assert digest(P/f)==h
    cases=[]
    for n in (4,8):
        units=orbit((1,)+(0,)*(n-1));source=[tuple(3*a for a in u) for u in units]
        words=[embed(u) for u in units]
        assert all(sq(z)==9 and trits(z)==(0,)*n for z in source)
        assert all(sq(v)==2*sq(z)==18 for v,z in zip(words,source))
        assert len({trits(v) for v in words})==2*n
        cases.append(sample_shell(f'3R-n{n}',words,4*n,'embedded',n))
    f=(0,2,0,0,-1,0,0,1,2,0,1,1,-1,-1,0,0)
    supplied=orbit(f)+orbit(conj(f));assert len(set(supplied))==64
    cases.append(sample_shell('given-conjugate-orbits-n16',supplied,16,'given',16))
    output={'manifest_sha256':digest(P/'manifest.json'),'shells':cases,'local':local_test()}
    write(P/'results.json',output)
if __name__=='__main__':run()
