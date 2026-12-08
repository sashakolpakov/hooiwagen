"""Independent finite arithmetic controls; no import of a neighboring solver."""
from itertools import product
from pathlib import Path
from hashlib import sha256
import json
import time

HERE = Path(__file__).resolve().parent


def ev(a, r, modulus):
    result = 0
    for c in reversed(a):
        result = (result*r+c) % modulus
    return result


def lift_root(r, n, p):
    roots = [r+p*j for j in range(p) if pow(r+p*j, n, p*p) == p*p-1]
    assert len(roots) == 1
    return roots[0]


def centered(a, modulus):
    return (a+modulus//2) % modulus-modulus//2


def distinct_primes():
    n, primes, roots, M = 2, (5, 13), (2, 5), 65
    lifts = [lift_root(r, n, p) for p, r in zip(primes, roots)]
    residues = [[pow(n, -1, p)*pow(r, j, p) % p for j in range(n)]
                for p, r in zip(primes, roots)]
    checked = false_without_boundary = active = 0
    counts = {}
    for t in product(*(range(p) for p in primes)):
        a = [centered(sum(t[i]*(M//primes[i])*residues[i][j] for i in range(2)), M)
             for j in range(n)]
        partials = [ev(a, rho, p*p) for p, rho in zip(primes, lifts)]
        assert all(c % p == 0 for c, p in zip(partials, primes))
        norm_count = member_count = 0
        for u in product(range(M), repeat=n):
            norm_integral = sum((a[j]+M*u[j])**2 for j in range(n)) % (M*M) == 0
            equations = [(partials[i]//p+(M//p)*ev(u, r, p)) % p == 0
                         for i, (p, r) in enumerate(zip(primes, roots))]
            member = all(equations)
            gated = norm_integral and all(equations[i] for i in range(2) if t[i] == 0)
            assert member == gated
            if all(t):
                assert member == norm_integral
                active += 1
            checked += 1
            false_without_boundary += bool(norm_integral and not member)
            norm_count += norm_integral
            member_count += member
        counts[str(t)] = [norm_count, member_count]
    assert false_without_boundary > 0
    return {'n': n, 'primes': primes, 'cosets': 65, 'words_checked': checked,
            'fully_active_words_checked': active,
            'norm_only_false_positives_on_boundary': false_without_boundary,
            'all_active_gate_and_boundary_syndrome_equivalences': True,
            'zero_coset_counts_norm_vs_membership': counts['(0, 0)']}


def two_pairs():
    n, p = 4, 17
    positive = (2, 8)
    negative = tuple(pow(r, -1, p) for r in positive)
    lifts = [lift_root(r, n, p) for r in positive]
    out = []
    for amplitudes in ((1, 1), (1, 0), (0, 1), (0, 0)):
        c = [centered(sum(a*pow(s, -j, p) for a, s in zip(amplitudes, negative)), p)
             for j in range(n)]
        assert sum(a*a for a in c) % p == 0
        parts = [ev(c, r, p*p) for r in lifts]
        assert all(z % p == 0 for z in parts)
        count_gate = count_member = count_extra = 0
        for u0, u1 in product(range(p), repeat=2):
            u = [u0, u1, 0, 0]
            z = [(parts[i]//p+ev(u, positive[i], p)) % p for i in range(2)]
            numerator_energy = sum((c[j]+p*u[j])**2 for j in range(n))
            assert numerator_energy % p == 0
            assert numerator_energy//p % p == 2*sum(a*b for a, b in zip(amplitudes, z)) % p
            gate = numerator_energy % (p*p) == 0
            member = z == [0, 0]
            if amplitudes[0]:
                extra = gate and z[1] == 0
            elif amplitudes[1]:
                extra = gate and z[0] == 0
            else:
                extra = member
            assert member == extra
            count_gate += gate; count_member += member; count_extra += extra
        assert count_member == 1
        assert count_gate == (p if any(amplitudes) else p*p)
        out.append({'amplitudes': amplitudes, 'norm_gate_count': count_gate,
                    'membership_count': count_member, 'gate_plus_remaining_syndrome': count_extra})
    return {'n': n, 'p': p, 'positive_roots': positive, 'cases': out}


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def rem(a, divisor, modulus):
    a = [x % modulus for x in a]
    while len(a) >= len(divisor):
        k, c = len(a)-len(divisor), a[-1]
        for j, d in enumerate(divisor):
            a[k+j] = (a[k+j]-c*d) % modulus
        a.pop()
    return a+[0]*(len(divisor)-1-len(a))


def negacyclic(a, b):
    n = len(a)
    c = [0]*n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            k = i+j
            c[k % n] += x*y*(1 if k < n else -1)
    return c


def quadratic(a, h):
    conjugate = [a[0]]+[-a[-j] for j in range(1, len(a))]
    return negacyclic(h, negacyclic(a, conjugate))[0]


def residue_degree_two():
    # X^4+1=(X²+X+2)(X²+2X+2) over F_3; these factors are conjugate.
    p, n = 3, 4
    f, g = [2, 1, 1], [2, 2, 1]
    e = [a for a in product(range(p), repeat=n)
         if rem(a, f, p) == [1, 0] and rem(a, g, p) == [0, 0]]
    assert len(e) == 1
    c = [centered(a, p) for a in e[0]]
    lifts = []
    for u0, u1, v0, v1 in product(range(p), repeat=4):
        fl = [f[0]+p*u0, f[1]+p*u1, 1]
        gl = [g[0]+p*v0, g[1]+p*v1, 1]
        if [a % (p*p) for a in mul(fl, gl)] == [1, 0, 0, 0, 1]:
            lifts.append((fl, gl))
    assert len(lifts) == 1
    gl = lifts[0][1]
    q_count = joint_count = members = 0
    for u in product(range(p), repeat=n):
        a = [c[j]+p*u[j] for j in range(n)]
        member = rem(a, gl, p*p) == [0, 0]
        gate = sum(x*x for x in a) % (p*p) == 0
        # eta = X+X^-1 = X-X^3.
        second = quadratic(a, [0, 1, 0, -1]) % (p*p) == 0
        assert member == (gate and second)
        q_count += gate; joint_count += gate and second; members += member
    assert (q_count, joint_count, members) == (27, 9, 9)
    return {'n': n, 'p': p, 'residue_degree': 2, 'centered_idempotent': c,
            'positive_hensel_factor_mod_9': gl, 'words_checked': p**n,
            'norm_gate_count': q_count, 'two_observables_count': joint_count,
            'membership_count': members}


def character_fibers():
    records = []
    for moduli in ((25,), (9, 9), (5, 13), (17, 17)):
        elements = list(product(*(range(m) for m in moduli)))
        N = len(elements)
        for t in elements:
            from fractions import Fraction
            from math import lcm
            D = lcm(*(Fraction(a, m).denominator for a, m in zip(t, moduli)))
            fibers = {}
            for x in elements:
                value = sum((Fraction(2*a*b, m) for a, b, m in zip(t, x, moduli)), Fraction()) % 1
                fibers[value] = fibers.get(value, 0)+1
            assert len(fibers) == D and set(fibers.values()) == {N//D}
        records.append({'group_moduli': moduli, 'group_size': N, 'characters_checked': N})
    return records


if __name__ == '__main__':
    start = time.monotonic()
    output = {'status': 'PASS', 'distinct_primes': distinct_primes(),
              'two_pairs_one_prime': two_pairs(), 'residue_degree_two': residue_degree_two(),
              'exact_character_fibers': character_fibers(),
              'checker_sha256': sha256(Path(__file__).read_bytes()).hexdigest()}
    output['seconds'] = time.monotonic()-start
    (HERE/'results.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps(output, indent=2))
