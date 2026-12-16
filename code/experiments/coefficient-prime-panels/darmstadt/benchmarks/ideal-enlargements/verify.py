"""Reconstruct nine finite enlargements and certify every added coset above the principal minimum."""
import argparse
import gzip
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from flint import fmpz, fmpz_poly

HERE = Path(__file__).resolve().parent


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, separators=(',', ':')).encode()).hexdigest()


def evaluate(x, root, modulus):
    value = 0
    for v in reversed(x):
        value = (value * root + v) % modulus
    return value


def rotate(v, j):
    if j > 0:
        return np.concatenate((-v[-j:], v[:-j]))
    if j < 0:
        return np.concatenate((v[-j:], -v[:-j]))
    return v


def star(v):
    return [v[0]] + [-a for a in v[:0:-1]]


class Ring:
    def __init__(self, n):
        self.n = n
        self.modulus = fmpz_poly([1] + [0] * (n - 1) + [1])

    def product(self, left, right):
        v = (fmpz_poly(left) * fmpz_poly(right)) % self.modulus
        return [int(v[j]) for j in range(self.n)]


class Certificate:
    def __init__(self, model, ring, x, q):
        self.ring, self.q = ring, q
        self.D, self.share, self.M = model['D'], model['share'], model['M']
        self.v, self.terms = model['v'], model['terms']
        assert 0 < self.share <= 32 and self.D > 0 and self.M > 0 and len(self.v) == ring.n
        self.filter_bound = sum(len(sites)*w for sites, w in self.terms)
        gram = ring.product(x, star(x))
        poly = [32*self.D*t for t in gram]
        for sites, weight in self.terms:
            assert weight >= 0 and 0 < len(sites) <= 3
            assert len({j for j, _ in sites}) == len(sites)
            f = [0]*ring.n
            for j, a in sites:
                assert 0 <= j < ring.n and abs(a) == 1
                f[j] = a
            ff = ring.product(f, star(f))
            poly = [t-self.share*q*weight*s for t,s in zip(poly, ff)]
        square = ring.product(self.v, star(self.v))
        test = ring.product(poly, square)
        assert star(poly) == poly and star(test) == test
        assert test[0] - sum(map(abs, test[1:])) > 32*self.D*q*self.M**2

    def lower(self, numerator, den, use_secant):
        # The dot products are summed before applying the large integer weight.
        assert (den*den)*self.ring.n < 2**62 and den*self.filter_bound < 2**62
        slope = np.zeros(self.ring.n, dtype=np.int64)
        gain = 0
        for sites, weight in self.terms:
            a = sum(c*rotate(numerator, j) for j,c in sites) % den
            if use_secant:
                gain += weight*int(a @ (den-a))
                h = 2*a-den
                for j,c in sites:
                    slope += weight*c*rotate(h, -j)
            else:
                nearest = np.minimum(a, den-a)
                gain += weight*int(nearest @ nearest)
        # One common positive denominator for theta*gain minus theta²*loss/4.
        top = 4*32*self.share*self.D*self.M**2*gain
        if use_secant:
            v = self.ring.product(self.v, slope.tolist())
            top -= self.share**2*sum(z*z for z in v)
        bottom = 4*(32*self.D*den*self.M)**2
        return -((-self.q*top)//bottom)


def orbit_labels(p, r, n):
    group = [pow(r,j,p) for j in range(2*n)]
    assert len(set(group)) == 2*n and group[n] == p-1
    remaining = bytearray([1])*p
    labels = []
    for t in range(1,p):
        if remaining[t]:
            labels.append(t)
            for k in group:
                remaining[t*k % p] = 0
    assert len(labels)*2*n == p-1
    return labels


def hnf_hash(n, modulus, root):
    sha = hashlib.sha256()
    for j in range(n):
        row = [0]*n
        row[0] = modulus if j == 0 else -pow(root,j,modulus) % modulus
        if j:
            row[j] = 1
        sha.update((('[' if j==0 else '')+'['+' '.join(map(str,row))+']\n').encode())
    footer = [1]+[0]*(n-1)+[1]
    sha.update((f']\n{n} {2*n} 0\n['+' '.join(map(str,footer))+']\n').encode())
    return sha.hexdigest()


def check(case, principal, expected_shell):
    tic = time.process_time()
    n, x = principal['rank'], principal['word']
    P, root = int(principal['P'],16), int(principal['root'],16)
    q = sum(z*z for z in x)
    assert principal['seed'] == expected_shell['seed'] == 0 and len(x) == n == expected_shell['rank']
    assert q == principal['squared_length'] == expected_shell['squared_minimum']
    assert principal['hnf_sha256'] == expected_shell['hnf_sha256'] == case['official'] == hnf_hash(n,P,root)
    assert fingerprint(x) == case['word_sha'] and evaluate(x,root,P) == 0
    assert pow(root,n,P) == P-1 and expected_shell['signed_firsts'] == 2*n
    ring = Ring(n)
    N = abs(int(ring.modulus.resultant(fmpz_poly(x))))
    assert N % P == 0 and (N//P).bit_length() == expected_shell['principal_index_bits']
    assert (N & -N).bit_length()-1 == case['dyadic_valuation']
    proofs = {name:Certificate(m,ring,x,q) for name,m in case['models'].items()}

    def generator(u, den):
        v = ring.product(x, list(map(int,u)))
        assert math.gcd(P,den)==1 and all(z % den == 0 for z in v)
        assert evaluate([z//den for z in v],root,P)==0

    indices = []
    odd = np.arange(n,dtype=np.int64)%2
    even = 1-odd
    ones = np.ones(n,dtype=np.int64)
    if n == 512:
        for name,u in (('all',ones),('even',even)):
            generator(u,2)
            lower = proofs['dyadic-'+name].lower(u,2,False)
            assert lower == case['dyadic-'+name] and lower > q
        generator(odd,2)
        indices.extend([2,4])
    primes = [p for p in range(2*n+1,8_000_001,2*n) if fmpz(p).is_prime()]
    assert len(primes)=={512:1080,1024:540}[n]
    selected = [p for p in primes if N%p==0 and P%p!=0]
    assert selected == [r['p'] for r in case['rings']]
    orbit_counts = {}
    for entry in case['rings']:
        p, r = entry['p'], entry['root']
        assert fmpz(p).is_prime() and (p-1) % (2*n)==0 and pow(r,n,p)==p-1
        assert N % p == 0 and N % (p*p) != 0 and evaluate(x,r,p)==0
        phases = np.array([pow(r,-j,p) for j in range(n)],dtype=np.int64)
        assert phases[0]==1 and np.all((rotate(phases,1)-r*phases)%p==0)
        generator(phases,p)
        labels = orbit_labels(p,r,n)
        patterns = ('00','01','10','11') if n==512 else ('00',)
        use31 = set(entry.get('theta31',[]))
        assert use31 <= set(labels)
        for pattern in patterns:
            dyadic = int(pattern[0])*even + int(pattern[1])*odd
            if n==512:
                generator(2*phases+p*dyadic,2*p)
            lows = []
            for label in labels:
                assert p*p < 2**62
                alpha = (phases*label)%p
                if n==512:
                    alpha = (2*alpha+p*dyadic)%(2*p)
                cert = proofs['split31' if label in use31 else 'split30']
                low = cert.lower(alpha,2*p if n==512 else p,True)
                assert low > q
                lows.append([label,low])
            summary = dict(count=len(lows), min=min(z for _,z in lows), sha256=fingerprint(lows))
            assert summary == entry['expected'][pattern]
        orbit_counts[p] = len(labels)*len(patterns)
        indices.extend([p,2*p,4*p] if n==512 else [p])
    assert sorted(indices)==case['expected_indices'] and len(indices)==len(set(indices))
    assert all(N%(P*d)==0 and N//(P*d)>1 for d in indices)
    return dict(rank=n,squared_minimum=q,signed_shell=2*n,over_principal=sorted(indices),
                tested_split_primes=len(primes),dyadic_valuation=case['dyadic_valuation'],
                nonzero_split_orbits_with_patterns=orbit_counts,cpu=time.process_time()-tic)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--physical-orbits',type=Path,default=HERE.parent/'physical-orbits')
    args=parser.parse_args()
    if not __debug__:
        parser.error('Run with assertions enabled.')
    inputs=json.loads((args.physical_orbits/'principal-orbits.json').read_bytes())
    shells=json.loads((args.physical_orbits/'checked.json').read_bytes())
    cases=json.loads(gzip.decompress((HERE/'certificates.json.gz').read_bytes()))
    for n in (512,1024):
        source=next(a for a in inputs if (a['rank'],a['seed'])==(n,0))
        principal=next(a for a in shells if (a['rank'],a['seed'])==(n,0))
        print(json.dumps(check(cases[str(n)],source,principal)),flush=True)
