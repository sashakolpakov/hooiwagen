"""Independent exact tests of the power-gadget decoder. Uses standard Python."""
from fractions import Fraction as F
from math import isqrt, lcm
from random import Random

from decode import decode


def reading(x, base):
    value = 0
    for digit in reversed(x):
        value = base*value + digit
    return value


def replay(result, n, base, modulus, target, syndrome):
    w = result.witness
    assert len(w) == n and all(isinstance(x, int) for x in w)
    assert reading(w, base) % modulus == syndrome % modulus
    assert target is not None or any(w)
    costs = sum((x-t)**2 for x,t in zip(w, target or (0,)*n))
    assert result.squared_distance == costs and result.ties >= 1
    if n >= 2:
        g_squared = (base**(2*n)-1)//(base**2-1)
        width_squared = (result.slices-1)**2 * modulus**2
        if target is None:
            assert width_squared <= 4*g_squared*(base**2+1)
        else:
            # Nearest plane plus independent rounding in the equality-kernel basis.
            assert width_squared <= modulus**2 + (base+1)**2*(n-1)*g_squared
        # At b=2 the carry interval contains at most 6 integers; larger b needs fewer.
        assert result.transitions <= (12+36*(n-2))*result.slices
    return costs


def residue_dp(n, base, modulus, target):
    """Price every syndrome by raw coordinate residues modulo q. Count all ties."""
    svp = target is None
    t = target or (F(0),)*n
    den = lcm(*(v.denominator for v in t))
    best = {(0, False): (0, 1)}
    power = 1
    for v in t:
        numerator = int(den*v)
        digit_options = []
        for a in range(modulus):
            z = a + modulus*((numerator-den*a)//(den*modulus))
            candidates = {z, z+modulus}
            if svp and not a:
                candidates.update((-modulus, 0, modulus))
            costs = {}
            for x in candidates:
                flag, cost = svp and x != 0, (den*x-numerator)**2
                old = costs.get(flag)
                if old is None or cost < old[0]:
                    costs[flag] = cost, 1
                elif cost == old[0]:
                    costs[flag] = cost, old[1]+1
            digit_options.extend((power*a % modulus, flag, cost, ties)
                                 for flag, (cost,ties) in costs.items())
        next_best = {}
        for (s, flag), (previous, count) in best.items():
            for step, use, price, ties in digit_options:
                key = (s+step) % modulus, flag or use
                cost = previous+price
                old = next_best.get(key)
                if old is None or cost < old[0]:
                    next_best[key] = cost, count*ties
                elif cost == old[0]:
                    next_best[key] = cost, old[1]+count*ties
        best = next_best
        power = power*base % modulus
    return {s: (F(cost, den**2), ties)
            for (s,flag),(cost,ties) in best.items() if flag == svp}


def small_checks():
    cvp_calls = svp_calls = tied = 0
    huge = 10**78+267
    for n in range(1,6):
        zero = (F(0),)*n
        half = (F(1,2),)*n
        rational = tuple(F((-1)**i*(7*i+3), 2*i+5) for i in range(n))
        translated = tuple(t + (-1)**i*(huge+i*i) for i,t in enumerate(rational))
        for b in range(2,5):
            for q in range(2,11):
                ref = residue_dp(n,b,q,None)[0]
                r = decode(n,b,q,syndrome=-q)
                replay(r,n,b,q,None,0)
                assert (r.squared_distance,r.ties) == ref
                svp_calls += 1
                for t in (zero,half,rational,translated):
                    ref = residue_dp(n,b,q,t)
                    for s in range(q):
                        supplied = s + (s%3-1)*q*19
                        r = decode(n,b,q,target=t,syndrome=supplied)
                        replay(r,n,b,q,t,s)
                        assert (r.squared_distance,r.ties) == ref[s], (n,b,q,s,t,r,ref[s])
                        tied += r.ties > 1
                        cvp_calls += 1
    print(f'small all-residue comparisons: {svp_calls} SVP and {cvp_calls} CVP; '
          f'{tied} CVPs had ties')


def physical_ball(n, q, target, syndrome, radius):
    """Enumerate physical integer coordinates in a Euclidean ball, without layers."""
    den = lcm(*(v.denominator for v in target))
    numer = tuple(int(den*x) for x in target)
    cutoff = F(radius)*den**2
    assert cutoff.denominator == 1
    best, ties, visited, layers = None, 0, 0, set()

    def search(i, total, spent):
        nonlocal best, ties, visited, layers
        if i == n:
            visited += 1
            if (total-syndrome) % q == 0:
                layer = (total-syndrome)//q
                if best is None or spent < best:
                    best, ties, layers = spent, 1, {layer}
                elif spent == best:
                    ties += 1
                    layers.add(layer)
            return
        rad = isqrt(int(cutoff)-spent)
        for x in range(-((rad-numer[i])//den),(numer[i]+rad)//den+1):
            search(i+1,total+(x<<i),spent+(den*x-numer[i])**2)
    search(0,0,0)
    assert best is not None
    return F(best,den**2), ties, layers, visited


def standard_moduli():
    for q,s,expected_cost,winning,nearest in (
            (3329,14,F(308,121),0,1), (12289,3679,F(311,121),-1,0)):
        n = (q-1).bit_length()
        t = tuple(F((7*i*i+5*i+8)%19-9,11) for i in range(n))
        raw = (reading(t,2)-s)/q
        assert abs(raw-nearest)<F(1,2)
        cost,ties,layers,visited = physical_ball(n,q,t,s,3)
        assert (cost,ties,layers) == (expected_cost,1,{winning})
        r = decode(n,2,q,target=t,syndrome=s)
        assert replay(r,n,2,q,t,s) == cost and r.ties == ties
        assert (reading(r.witness,2)-s)//q == winning != nearest
        print(f'n={n}, q={q}, syndrome={s}: distance^2={cost}, ties={ties}, '
              f'nearest plane={nearest}, winning plane={winning}, ambient ball points={visited}')


def large_moduli():
    rng = Random(854729)
    for n,q in ((256, (1<<256)-189), (512,(1<<512)-(1<<128)-2)):
        t = tuple(F(rng.randrange(-1000,1001), 257) for _ in range(n))
        s = rng.randrange(q)
        r = decode(n,2,q,target=t,syndrome=s)
        cost = replay(r,n,2,q,t,s)
        parity = 'odd' if q%2 else 'even'
        print(f'n={n}, q={q.bit_length()} bits ({parity}): witness distance^2={cost}, '
              f'ties reported={r.ties}, slices={r.slices}, transitions={r.transitions}')


if __name__ == '__main__':
    small_checks()
    standard_moduli()
    large_moduli()
