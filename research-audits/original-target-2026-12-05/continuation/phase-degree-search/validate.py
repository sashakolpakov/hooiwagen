"""Independent finite validation with full circular supports and every Galois automorphism."""
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations,product
import json,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
BAND=(67,34,9,-26,-33,-30,-8,4,12,8,4)
FILTER=(4,4,4,-2,-4,-9,-4,-2,4,4,4)

def hash_file(p):return sha256(p.read_bytes()).hexdigest()

def rotate(v):return (-v[-1],)+v[:-1]
def rotations(v):
    result=set();w=v
    for _ in range(2*len(v)):result.add(w);w=rotate(w)
    assert len(result)==2*len(v) and w==v
    return result
def circum(n,i,j):
    gap=abs(i-j)
    if gap<len(BAND):return BAND[gap]
    if n-gap<len(BAND):return -BAND[n-gap]
    return 0
def sparse(n,terms):
    v=[0]*n
    for i,a in terms:
        j,r=divmod(i,n)
        v[r]+=(-1 if j%2 else 1)*a
    return tuple(v)
def check_degree(n):
    # sigma_b fixes gamma_a iff X^(ab)bar(f)(X^b)f(X)=X^a bar(f)(X)f(X^b).
    f=[(0,1),(1,-1),(3,1)];c=[(-i,x) for i,x in f]
    counts=[];comparisons=0
    for a in range(2*n):
        stabilizer=[]
        for b in range(1,2*n,2):
            lhs=sparse(n,((a*b+b*i+j,x*y) for i,x in c for j,y in f))
            rhs=sparse(n,((a+i+b*j,x*y) for i,x in c for j,y in f))
            if lhs==rhs:stabilizer.append(b)
            comparisons+=1
        counts.append(stabilizer)
    return counts,comparisons

def check(n):
    gram=tuple(tuple(circum(n,i,j) for j in range(n)) for i in range(n))
    cols=[sparse(n,((a+j,c) for a,c in enumerate(FILTER))) for j in range(n)]
    for i in range(n):
        for j in range(n):
            assert sum(x*y for x,y in zip(cols[i],cols[j]))+51*(i==j)==4*gram[i][j]
    # q0=5 cannot have energy <=66: the support has <=5 entries and a cyclic gap
    # of at least ceil(n/5)>10. Rotating after it gives (P(J)x)_0=4*x_0.
    assert (n+4)//5>10 and 51*5+16>4*66 and 51*6>4*66
    anchors={};minima={};hit=defaultdict(set);start=time.perf_counter()
    for s in range(1,5):
        trials=0;least=None
        for tail in combinations(range(1,n),s-1):
            pos=(0,)+tail
            # All circular distances and seam signs come directly from full G.
            edges=[(i,j,2*gram[pos[i]][pos[j]]) for i in range(s) for j in range(i)]
            for ss in product((-1,1),repeat=s-1):
                signs=(1,)+ss
                q=s*67+sum(z*signs[i]*signs[j] for i,j,z in edges)
                trials+=1;least=q if least is None else min(least,q)
                if q<=66:
                    v=sparse(n,zip(pos,signs));hit[q]|=rotations(v)
        anchors[s]=trials;minima[s]=least
    assert 4*67>66
    f=sparse(n,[(0,1),(1,-1),(3,1)]);c=sparse(n,[(0,1),(-1,-1),(-3,1)])
    g=sparse(n,[(0,1),(1,-1)])
    assert set(hit)=={63,66} and hit[63]==rotations(f)|rotations(c)
    assert not (rotations(f)&rotations(c)) and hit[66]==rotations(g)
    phase,compared=check_degree(n)
    assert all(stab==[1] for stab in phase)
    return {'n':n,'full_gram_entries_compared':n*n,'anchored_sign_supports_by_size':anchors,
            'min_by_number_of_unit_coefficients':minima,'q_of_single_abs_two':268,
            'signed_shell_sizes':{q:len(pts) for q,pts in sorted(hit.items())},
            'all_phase_stabilizers':phase,'galois_comparisons':compared,
            'seconds_after_gram':time.perf_counter()-start}
if __name__=='__main__':
    m=json.loads((HERE/'manifest.json').read_text())
    assert all(hash_file(HERE/f)==h for f,h in m['source_hashes'].items())
    results={'manifest_sha256':hash_file(HERE/'manifest.json'),'previous_menu_attempted':0,'cases':[check(n) for n in (64,128)]}
    (HERE/'finite-validation.json').write_text(json.dumps(results,indent=2)+'\n')
    for c in results['cases']:
        print(c['n'],c['signed_shell_sizes'],sum(c['anchored_sign_supports_by_size'].values()),c['galois_comparisons'])
