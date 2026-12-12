"""Compare the band/syndrome recurrence with direct rational-coordinate enumeration."""
from itertools import product
from math import isqrt

N, P, ROOT = 4, 17, 2
ROOT2 = next(r for r in range(ROOT, P**2, P) if pow(r,N,P**2) == P**2-1)
V = [pow(ROOT,j,P) for j in range(N)]
V[0] -= P*((sum(x*ROOT2**j for j,x in enumerate(V))//P)%P)


def member(y):
    """Test y/p in the signed ideal P_ideal / bar(P_ideal) at its two places."""
    return (all((u-y[0]*v)%P == 0 for u,v in zip(y,V))
            and sum(u*ROOT2**j for j,u in enumerate(y))%P**2 == 0)


def energy(y):
    return 3*sum(x*x for x in y) + 2*sum(x*z for x,z in zip(y,y[1:])) - 2*y[-1]*y[0]


def interval(offset,radius):
    return range(-((offset+radius)//P), (radius-offset)//P+1)


def recurrence(target,cap,nonzero):
    radius = isqrt(cap)  # h >= I
    best = None
    for j in range(P):
        offsets = [j*v-t for v,t in zip(V,target)]
        domains = [interval(o,radius) for o in offsets]
        for first in domains[0]:
            e0 = P*first+offsets[0]
            states = {(e0,first%P,bool(j or first)):(3*e0**2,(first,))}
            for i in range(1,N):
                next_states = {}
                for (last,residue,used),(cost,word) in states.items():
                    for k in domains[i]:
                        e = P*k+offsets[i]
                        state = (e,(residue+k*ROOT**i)%P,used or bool(k))
                        candidate = (cost+3*e**2+2*last*e,word+(k,))
                        if state not in next_states or candidate<next_states[state]:
                            next_states[state] = candidate
                states = next_states
            for (last,residue,used),(cost,word) in states.items():
                if residue or (nonzero and not used):
                    continue
                y = tuple(j*v+P*k for v,k in zip(V,word))
                candidate = (cost-2*last*e0,y)
                if best is None or candidate<best:
                    best = candidate
    assert best and member(best[1])
    return best


def direct(target,cap,nonzero):
    radius = isqrt(cap)
    best = None
    # Use the physical first coefficient and p² congruence directly.
    for start in range(target[0]-radius,target[0]+radius+1):
        domains = []
        for i in range(1,N):
            lo = target[i]-radius
            domains.append(range(lo+(start*V[i]-lo)%P,target[i]+radius+1,P))
        for tail in product(*domains):
            y = (start,)+tail
            if (nonzero and not any(y)) or not member(y):
                continue
            cost = energy(tuple(u-v for u,v in zip(y,target)))
            candidate = (cost,y)
            if best is None or candidate<best:
                best = candidate
    return best


if __name__ == '__main__':
    assert pow(ROOT,N,P)==P-1 and member(V)
    # P*(X-ROOT) is a nonzero scaled intersection word; zero is a CVP incumbent.
    # All printed energies are scaled by p².
    for target in [(0,0,0,0),(7,9,-18,21),(46,-5,39,-25)]:
        svp = not any(target)
        cap = energy((-P*ROOT,P,0,0)) if svp else energy(target)
        ans = recurrence(target,cap,svp)
        assert ans == direct(target,cap,svp)
        print('target numerator',target,'scaled energy',ans[0],'word numerator',ans[1])
