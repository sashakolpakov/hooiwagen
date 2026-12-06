"""Exact SVP and CVP on a negacyclic graph with one modified CRT slot."""

from fractions import Fraction
from itertools import product

from sympy import Matrix, diag, eye, zeros

from small_modulus_recovery import bounded_cvp


N, P, ROOT, SCALAR = 4, 17, 2, 2
PROJECTOR = tuple(pow(N, -1, P)*pow(ROOT, -i, P) % P for i in range(N))


def graph_basis():
    # Construct the ideal graph from multiplication by h in F_p[X]/(X^4+1).
    shift = zeros(N)
    shift[0, -1] = -1
    for j in range(N-1):
        shift[j+1, j] = 1
    e = sum((v*shift**j for j, v in enumerate(PROJECTOR)), zeros(N)).applyfunc(lambda a: a % P)
    assert (e*e-e).applyfunc(lambda a: a % P) == zeros(N)
    h = SCALAR*eye(N) + e
    basis = diag(eye(N), P*eye(N))
    basis[N:, :N] = h
    return basis.T.lll().T


def nearest(residue, twice_target):
    a = residue + P*((twice_target - 2*residue)//(2*P))
    choices = [a, a+P]
    error = min(abs(2*x - twice_target) for x in choices)
    return [x for x in choices if abs(2*x - twice_target) == error]


def trellis(target, svp):
    minima = {}
    for total in range(P):
        states = {(0, False): (0, [()])}
        for i, e in enumerate(PROJECTOR):
            following = {}
            for a in range(P):
                b = (SCALAR*a + total*e) % P
                lifts = list(product(nearest(a, target[i]), nearest(b, target[N+i])))
                if svp and a == b == 0:
                    lifts.extend(((P, 0), (-P, 0), (0, P), (0, -P)))
                for x, y in lifts:
                    cost = (2*x-target[i])**2 + (2*y-target[N+i])**2
                    for (syndrome, used), (old_score, prefixes) in states.items():
                        key = ((syndrome + a*pow(ROOT, i, P)) % P, svp and bool(used or x or y))
                        score = old_score + cost
                        if key not in following or score < following[key][0]:
                            following[key] = (score, [])
                        if score == following[key][0]:
                            following[key][1].extend(w + ((x, y),) for w in prefixes)
            states = following
        score, pairs = states[(total, svp)]
        for word in pairs:
            x, y = zip(*word)
            minima[x+y] = score
    best = min(minima.values())
    return best, {word for word, cost in minima.items() if cost == best}


def check(target, svp):
    score, found = trellis(target, svp)
    basis = graph_basis()
    center = [Fraction(x) for x in basis.inv()*Matrix(target)/2]
    gram = (basis.T*basis).tolist()
    coords, _ = bounded_cvp(gram, center, Fraction(score, 4))
    direct = {tuple(basis*Matrix(x)) for x in coords if any(x) or not svp}
    assert direct == found and all(sum((2*x-u)**2 for x, u in zip(w, target)) == score for w in direct)
    slots = sorted({sum(w[i]*ROOT**i for i in range(N)) % P for w in found})
    print(f"{'SVP' if svp else 'CVP'} squared_distance={Fraction(score, 4)} "
          f"ties={len(found)} slots={slots} witness={min(found)}")
    return slots


if __name__ == "__main__":
    check([0]*(2*N), True)
    slots = check([15, -11, 6, 3, -13, 24, 7, -2], False)
    assert 0 not in slots
