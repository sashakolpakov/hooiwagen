"""Compare two original coefficient words with published vectors on the identical HNF."""
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

HERE=Path(__file__).resolve().parent

def word_hash(word):
    return hashlib.sha256(json.dumps(word,separators=(',',':')).encode()).hexdigest()

def verify_hnf(n,m,P,r,sha):
    phi=([1]*(n+1) if m==n+1 else [1]+[0]*(n-1)+[1])
    assert (n,m) in ((60,61),(256,512)) and sum(a*pow(r,j,P) for j,a in enumerate(phi))%P==0
    digest=hashlib.sha256();digest.update(b'[');powers=[pow(r,j,P) for j in range(n)]
    for j,t in enumerate(powers):
        row=[P if j==0 else (-t)%P]+[int(k==j) for k in range(1,n)]
        digest.update(('['+' '.join(map(str,row))+']\n').encode())
    digest.update((f']\n{n} {m} 0\n['+' '.join(map(str,phi))+']\n').encode())
    assert digest.hexdigest()==sha
    return powers

def check_word(word, powers, P):
    assert len(word)==len(powers) and all(type(x) is int for x in word)
    # In the organizer's row basis the last n-1 coordinates are the corresponding
    # physical coefficients, and the first HNF row has leading coefficient P.
    head = word[0]-sum(x*((-p)%P) for x,p in zip(word[1:],powers[1:]))
    assert head%P==0 and sum(x*p for x,p in zip(word,powers))%P==0
    return head//P, sum(x*x for x in word)

def rotate(word,m):
    last=word[-1]
    if m==len(word)+1:
        return [-last]+[x-last for x in word[:-1]]
    return [-last]+word[:-1]

def run():
    source=json.loads(gzip.decompress((HERE/'vectors.json.gz').read_bytes()))
    results={}
    for key,case in source['cases'].items():
        n,m=case['rank'],case['conductor'];P,r=int(case['modulus'],16),int(case['root'],16)
        powers=verify_hnf(n,m,P,r,case['original_sha256'])
        project=case['project'];x=project['word'];k,q=check_word(x,powers,P)
        assert word_hash(x)==project['word_sha'] and q==project['q']
        price=[]
        for row in case['public']:
            word=row['word'];h,v=check_word(word,powers,P)
            assert word_hash(word)==row['word_sha'] and v==row['exact_squared_norm']
            orbit=[];matches=[];w=word
            for j in range(m):
                _,value=check_word(w,powers,P);orbit.append(value)
                if w==x or w==[-a for a in x]:matches.append(j)
                w=rotate(w,m)
            assert w==word
            if n==60:assert min(orbit)==q and len(matches)==1
            else:assert min(orbit)==max(orbit)==v and not matches
            price.append(dict(public_q=v,source=row['source'],head_hnf=h,orbit_min=min(orbit),project_signed_match_at=matches))
        lowest=min(x['public_q']for x in price);gain=100*Fraction(lowest-q,lowest)
        results[key]=dict(project_q=q,project_head_hnf=k,listed_min=lowest,squared_percent=float(gain),rows=price)
        print(n,m,q,lowest,f'{float(gain):.8f}%',[(v['public_q'],v['orbit_min'],v['project_signed_match_at'])for v in price])
    return results
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable integer checks.')
    run()
