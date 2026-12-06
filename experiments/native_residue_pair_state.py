"""Check a normalized native difference state, including its spare-bit erasure.

Production tables use only attained residue keys. Exhaustive pair unranking
and a separate native-ball enumeration audit the small example afterwards.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product

from flint import fmpq_mat
from folded_anchor_windows import energy, evaluate, native_basis
from native_failed_response import ball, matrix
from native_full_lane_join import lll_basis, matmul, transpose


def suffixes(weights, prime, work):
    tables = [{0: 1}]
    for w in reversed(weights):
        old = tables[-1]
        nxt = Counter(old)
        for r, count in old.items():
            nxt[(r+w) % prime] += count
        tables.append(dict(nxt))
        work['suffix digit transitions'] += 2*len(old)
    return list(reversed(tables))


def native_moments(weights, prime, work):
    dim = len(weights)
    old = {0: (1, (0,)*dim, 0)}
    widths = [1]
    for j,w in enumerate(weights):
        out = {}
        for r,(count,coordinate,total_energy) in old.items():
            for b in (0,1):
                key = (r+b*w) % prime
                num,first,second = out.get(key, (0, (0,)*dim, 0))
                first = [e+f for e,f in zip(first,coordinate)]
                first[j] += b*count
                out[key] = (num+count, tuple(first), second+total_energy+b*count)
                work['source moment offers'] += 1
        old=out
        widths.append(len(old))
    return old,widths


def root_unrank(residue, rank, weights, prime, suffix):
    bits=[]
    for j,w in enumerate(weights):
        count=suffix[j+1].get(residue,0)
        bit=int(rank>=count)
        if bit:
            rank-=count
            residue=(residue-w) % prime
        bits.append(bit)
    assert rank==residue==0
    return tuple(bits)


def erase_control(c,weights,p,counts,total,work):
    """Factor the actual coefficient of every pair into physical and nuisance amplitudes."""
    unpinned=[i for i,ci in enumerate(c) if ci==0]
    offset=sum(w for w,ci in zip(weights,c) if ci==1) % p
    ws=[weights[i] for i in unpinned]
    tail=suffixes(ws,p,work)
    def weight(j,r):
        return sum((Q(k,counts[(r+a)%p]) for a,k in tail[j].items()),Q(0))
    Z=weight(0,offset)
    for t in product((0,1),repeat=len(ws)):
        r=offset
        prob=Q(1)
        for j,(bit,w) in enumerate(zip(t,ws)):
            q0=weight(j+1,r)
            q1=weight(j+1,(r+w)%p)
            assert q0+q1==weight(j,r)
            prob*= (q1 if bit else q0)/(q0+q1)
            r=(r+bit*w)%p
        assert (Z/total)*prob==Q(1,total*counts[r])
        work['pair erasure checks']+=1
    return Z/total


def run():
    n,p,omega=8,113,35
    weights=[pow(omega,i,p) for i in range(n)]
    seed=native_basis(n,p,omega)
    rows=matmul(transpose(lll_basis(matmul(seed,transpose(seed)))),seed)
    B=min(map(energy,rows))
    work=Counter()
    total=2**n
    M,widths=native_moments(weights,p,work)
    counts={r:v[0] for r,v in M.items()}
    suffix=suffixes(weights,p,work)
    assert counts==suffix[0]
    # Both registers have the unbiased product marginal. Conditional on one
    # attained class they are independent. No winning class enters this sum.
    expected=2*sum((e-Q(sum(i*i for i in m),k) for k,m,e in M.values()),Q(0))/total
    positive=1-Q(len(counts),total)
    lower=positive-expected/(B+1)
    assert lower>0
    # Audit every pair represented by the actual initial state. The weight
    # of an output word is the sum of the weights of its preimages.
    measured=Counter()
    for first in product((0,1),repeat=n):
        r=sum(i*w for i,w in zip(first,weights))%p
        for rank in range(counts[r]):
            second=root_unrank(r,rank,weights,p,suffix)
            z=tuple(a-b for a,b in zip(first,second))
            assert evaluate(z,omega,p)==0
            measured[z]+=Q(1,total*counts[r])
            work['audited pair indices']+=1
    masses=Counter()
    for z,prob in measured.items():
        assert prob==erase_control(z,weights,p,counts,total,work)
        masses[energy(z)]+=prob
    assert sum(measured.values())==1 and sum(e*v for e,v in masses.items())==expected
    # Independent full original shell check.
    gram=matmul(rows,transpose(rows))
    points,nodes=ball(matrix(fmpq_mat(gram)),(0,)*n,Q(B))
    shell=Counter()
    for z in points:
        if any(z):
            word=tuple(sum(v*r[i] for v,r in zip(z,rows)) for i in range(n))
            assert evaluate(word,omega,p)==0
            shell[energy(word)]+=1
    mu=min(shell)
    assert masses[mu]/positive==Q(20,27)
    print('input, incumbent, reached widths', (n,p,omega),B,widths)
    print('nonzero mass, expected energy, certified positive mass through cap',positive,expected,lower)
    print('physical masses',dict(sorted(masses.items())))
    print('physical support per energy',dict(sorted(Counter(map(energy,measured)).items())))
    print('conditional ground mass',masses[mu]/positive)
    print('source/audit work',dict(work),'independent original ball',dict(shell),'nodes',nodes)


if __name__=='__main__':
    run()
