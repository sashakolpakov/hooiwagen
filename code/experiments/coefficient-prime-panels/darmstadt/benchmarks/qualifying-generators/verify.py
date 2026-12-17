"""Offline verification of full original generators, archived sieve emissions and clocks."""
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
N = 512
PINS = ('3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf',
        '19d52d8f7dfd33519108f26020af59fdb73d4430901798b3f018216c4881ff6d')

def sha(data):
    return hashlib.sha256(data).hexdigest()

def row_line(row):
    return '['+' '.join(map(str,row))+']\n'

def ring_square(a):
    d=len(a)
    out=[0]*(2*d-1)
    for i,t in enumerate(a):
        out[2*i]+=t*t
        for j in range(i):out[i+j]+=2*t*a[j]
    return [v-(out[d+i] if d+i<len(out) else 0) for i,v in enumerate(out[:d])]

def absolute_norm(a):
    while len(a)>1:
        even,odd=ring_square(a[::2]),ring_square(a[1::2])
        a=[even[0]+odd[-1]]+[even[j]-odd[j-1] for j in range(1,len(even))]
    return abs(a[0])

def regenerate(seed,p,r):
    first=[p]+[-pow(r,j,p)%p for j in range(1,N)]
    raw=('['+''.join(row_line([v]+[int(j==i) for j in range(1,N)]) for i,v in enumerate(first))+']\n'
         +f'512 1024 {seed}\n'+row_line([1]+[0]*(N-1)+[1])).encode()
    assert sha(raw)==PINS[seed] and pow(r,N,p)==p-1
    return first

def run():
    start=time.process_time()
    fixture=json.loads(gzip.decompress((HERE/'words.json.gz').read_bytes()))
    result=[]
    for seed,item in enumerate(fixture):
        p,r=int(item['modulus'],16),int(item['root'],16)
        first=regenerate(seed,p,r)
        def grade(w):
            assert len(w)==N and all(type(v) is int for v in w)
            h0,rem=divmod(w[0]-sum(c*t for c,t in zip(w[1:],first[1:])),p)
            assert rem==0
            assert h0*p+sum(c*t for c,t in zip(w[1:],first[1:]))==w[0]
            return sum(v*v for v in w)
        B=item['board']
        assert B**(N//2) < p*N**N <= (B+1)**(N//2)
        indices={}
        coords={}
        for record in item['words']:
            w=record['word'];q=grade(w)
            assert 0<q<=B and q==record['q'] and q not in indices
            norm=absolute_norm(w)
            index,rem=divmod(norm,p)
            assert rem==0 and hex(index)==record['principal_index_hex']
            indices[q]=index;coords[q]=w
        pairs=[(a,b) for a,b in itertools.combinations(sorted(indices),2) if math.gcd(indices[a],indices[b])==1]
        assert len(pairs)==[20,9][seed] and (min(indices),sorted(indices)[1]) in pairs
        rows=json.loads(gzip.decompress((HERE/f'frame-{seed}.json.gz').read_bytes()))
        assert len(rows)==112 and all(grade(row)>0 for row in rows)
        arms=[]
        for j,arm in enumerate(item['arms']):
            lines=(HERE/arm['log']).read_text().splitlines()
            stage=[(i,float(l.split()[-1])) for i,l in enumerate(lines) if l.startswith('stage ')]
            emitted=[]
            for i,l in enumerate(lines):
                if not l.startswith('lift '):continue
                coefficients=list(map(int,l.split()[1:]));assert len(coefficients)==len(rows)
                w=[sum(c*v for c,v in zip(coefficients,column)) for column in zip(*rows)]
                bracket=[max((t for k,t in stage if k<i),default=0),min((t for k,t in stage if k>i),default=arm['native_cpu'])]
                emitted.append((grade(w),i,w,bracket))
            q,_,word,bracket=min(emitted)
            assert q==arm['q'] and coords[q]==word and bracket[1]<=arm['native_cpu']
            arms.append(dict(arm=arm['name'],q=q,emissions=len(emitted),native_cpu_interval=bracket,
                             full_native_cpu=arm['native_cpu'],terminal_q_recorded=arm['terminal_q']))
        result.append(dict(seed=seed,board=B,qualifiers=len(indices),coprime_pairs=len(pairs),
                           lowest_pair=sorted(indices)[:2],arms=arms))
    print(json.dumps(dict(results=result,verification_cpu=time.process_time()-start),indent=2))


if __name__=='__main__':run()
