"""Exact rational closest-point and kissing-number checks on classical Craig lattices."""

from fractions import Fraction
from itertools import combinations
from math import comb, isqrt, lcm


def project_and_translate(target):
    p = len(target)
    mean = sum(map(Fraction, target)) / p
    target = [Fraction(t) - mean for t in target]
    rounded = [t // p for t in target]
    largest = sorted(range(p), key=lambda i: target[i] / p - rounded[i], reverse=True)
    for i in largest[:-sum(rounded)]:
        rounded[i] += 1
    base = [p * x for x in rounded]
    assert sum(base) == 0
    return [t - x for t, x in zip(target, base)], base, p * mean**2


def optimum(target, depth, *, shortest=False):
    p = len(target)
    assert 1 <= depth < p and (not shortest or not any(target))
    residual, base, normal = project_and_translate(target)
    scale = lcm(*(v.denominator for v in residual))
    center = [int(v * scale) for v in residual]
    cap = sum(v*v for v in center)
    if shortest:
        cap = min(2*p*p, comb(2*depth, depth))
        for h in range(1, p//2 + 1):
            if comb(p, h) > p**(depth - 1):
                cap = min(cap, 2*h)
                break

    zero = (0,) * (depth - 1)
    states = {(0, zero, False): (0, 1, ())}
    for i, b in enumerate(center):
        moments = tuple(pow(i, j, p) for j in range(1, depth))
        next_layer = {}
        for (total, syndrome, used), (cost, count, prefix) in states.items():
            radius = isqrt(cap - cost)
            for a in range(-((radius-b)//scale), (radius+b)//scale + 1):
                updated = tuple((x + a*m) % p for x, m in zip(syndrome, moments))
                key = (total + a, updated, used or (shortest and a != 0))
                distance = cost + (scale*a-b)**2
                old = next_layer.get(key)
                if old is None or distance < old[0]:
                    next_layer[key] = (distance, count, prefix+(a,))
                elif distance == old[0]:
                    next_layer[key] = (distance, old[1]+count, old[2])
        states = next_layer
    cost, count, word = states[0, zero, shortest]
    return normal + Fraction(cost, scale**2), count, tuple(x+b for x,b in zip(word,base))


def moment_zero(word, depth):
    p = len(word)
    return sum(word) == 0 and all(sum(x*pow(i,j,p) for i,x in enumerate(word)) % p == 0
                                  for j in range(1, depth))


def check_shell(p, depth):
    # At norm 2s, Craig's lower bound forces s positive and s negative unit entries.
    subsets = list(combinations(range(p), depth))
    buckets = {}
    for indices in subsets:
        key = tuple(sum(pow(i,j,p) for i in indices) % p for j in range(1,depth))
        buckets[key] = buckets.get(key, 0) + 1
    collisions = sum(c*(c-1) for c in buckets.values())
    mu, count, witness = optimum([0]*p, depth, shortest=True)
    assert collisions and mu == 2*depth and count == collisions
    assert moment_zero(witness,depth) and sum(x*x for x in witness) == mu
    print(f"p={p} depth={depth} squared_minimum={mu} kissing_number={count}")


def check_target(p, depth, k):
    # All nearest points in A are obtained by raising exactly k of the floors.
    target = [Fraction(k,p)]*p
    target[-1] -= k
    floors = [x // 1 for x in target]
    expected = set()
    for inds in combinations(range(p), k):
        member = tuple(v + (i in inds) for i,v in enumerate(floors))
        if moment_zero(member, depth):
            expected.add(member)
    assert expected
    # A large translation and a normal component exercise both preprocessing steps.
    shift = [p*10**30, -p*10**30] + [0]*(p-2)
    normal = Fraction(1,3)
    shifted = [t+a+normal for t,a in zip(target,shift)]
    distance, count, word = optimum(shifted, depth)
    assert distance == Fraction(k*(p-k),p) + p*normal**2
    assert count == len(expected) and tuple(x-a for x,a in zip(word,shift)) in expected
    print(f"p={p} depth={depth} target_distance_squared={distance} closest_points={count}")


def check_dual_depth_two(p, expected_minimum, expected_count):
    from sympy import eye, ones

    from nonfree_minima import energy, enumerate_ball

    # In the basis e_i-e_(p-1) of A the first moment has coefficients i+1 mod p.
    n = p-1
    basis = eye(n)
    basis[0,0] = p
    for i in range(1,n):
        basis[0,i] = -(i+1)
    gram = (basis.T*(eye(n) + ones(n))*basis).inv()
    scale = lcm(*(int(z.q) for z in gram))
    integral = tuple(tuple(int(z) for z in row) for row in (scale*gram).tolist())
    points, _ = enumerate_ball(integral, (p-1)*scale//p)
    costs = [energy(integral, word) for word in points]
    assert Fraction(min(costs),scale) == expected_minimum
    assert costs.count(min(costs)) == expected_count
    print(f"p={p} dual_depth=2 squared_minimum={expected_minimum} kissing_number={expected_count}")


if __name__ == "__main__":
    check_shell(7, 2)
    check_shell(11, 3)
    check_target(7, 1, 3)
    check_target(7, 2, 3)
    check_dual_depth_two(7, Fraction(4,7), 42)
    check_dual_depth_two(11, Fraction(10,11), 132)
    check_dual_depth_two(13, Fraction(12,13), 26)
