"""A changing Hermitian profile at a fixed exact-SVP decision cap.

Run python3 experiments/constant_cap_profile_switch.py with python-flint and
PARI/GP. The input is the evaluation ideal at 11 modulo 193 in Z[zeta_64].
Every numerical query asks the same question at squared energy three. This
small integral-coefficient fixture acquires its profile superset by sparse
coefficient enumeration, and simulates the final prescribed-generator search
by a finite ball. Neither substitution is the general quantum algorithm.
"""

from collections import Counter
from itertools import combinations, product
from math import isqrt
from subprocess import run

from flint import fmpz_mat


N, CAP = 32, 3
SOURCE = (193, 11)


def evaluate(word, a, modulus):
    h = 0
    for c in reversed(word):
        h = (h * a + c) % modulus
    return h


def conjugate_norm(word):
    h = [0] * N
    support = [(i, a) for i, a in enumerate(word) if a]
    for i, a in support:
        for j, b in support:
            h[(i-j) % N] += a * b if i >= j else -a * b
    return tuple(h)


def ball(normalized=False):
    # In the normalized list rotate a nonzero site to index 0, and change
    # its sign if necessary. Squared cap three permits only signed ones.
    for weight in range(1, CAP + 1):
        if normalized:
            supports = ((0,) + p for p in combinations(range(1, N), weight - 1))
            signs = [(1,) + s for s in product((-1, 1), repeat=weight - 1)]
        else:
            supports = combinations(range(N), weight)
            signs = list(product((-1, 1), repeat=weight))
        for positions in supports:
            for ss in signs:
                v = [0] * N
                for i, a in zip(positions, ss):
                    v[i] = a
                yield tuple(v)


def abs_norm(h):
    m = fmpz_mat([[h[(i-j) % N] * (1 if i >= j else -1)
                   for j in range(N)] for i in range(N)])
    return abs(int(m.det()))


def prime_divisors(k):
    out, p = [], 2
    while p * p <= k:
        if k % p == 0:
            out.append(p)
            while k % p == 0:
                k //= p
        p += 1
    if k > 1:
        out.append(k)
    return out


def lift_root(a, p, k):
    root, modulus = a, p
    for _ in range(1, k):
        new_modulus = modulus * p
        error = (pow(root, N, new_modulus) + 1) % new_modulus
        derivative = N * pow(root, N-1, p) % p
        root += modulus * ((-(error // modulus) * pow(derivative, -1, p)) % p)
        modulus = new_modulus
    assert pow(root, N, modulus) == modulus - 1
    return root


def prime_menu():
    p0, a0 = SOURCE
    assert pow(a0, N, p0) == p0 - 1
    candidates = {conjugate_norm(x) for x in ball(normalized=True)}
    approved = {h for h in candidates if evaluate(h, a0, p0) == 0}
    menu, relative_norms = Counter(), {}
    for h in approved:
        norm = abs_norm(h)
        index, rem = divmod(isqrt(norm), p0)
        assert rem == 0 and (p0 * index) ** 2 == norm
        relative_norms[h] = index
        size_check = 1
        for p in prime_divisors(norm):
            # Every divisor splits in this specific fixture. Confirm it.
            roots = [a for a in range(1, p) if pow(a, N, p) == p - 1]
            assert len(roots) == N
            for a in roots:
                exponent = 0
                while evaluate(h, lift_root(a, p, exponent + 1), p ** (exponent + 1)) == 0:
                    exponent += 1
                if p == p0 and a in (a0, pow(a0, -1, p0)):
                    exponent -= 1
                assert exponent >= 0
                size_check *= p ** exponent
                if exponent:
                    menu[p, a] = max(menu[p, a], exponent)
        assert size_check == index ** 2
    return len(candidates), relative_norms, menu


def impose(basis, prime, old_count):
    p, a = prime
    old_modulus = p ** old_count
    modulus = p * old_modulus
    root = lift_root(a, p, old_count + 1)
    r = [evaluate([int(basis[i, j]) for i in range(N)], root, modulus) for j in range(N)]
    assert all(v % old_modulus == 0 for v in r)
    r = [v // old_modulus for v in r]
    pivot = next(j for j in range(N) if r[j])
    pivot_inv = pow(r[pivot], -1, p)
    trial = fmpz_mat(basis)
    for j in range(N):
        multiplier = r[j] * pivot_inv % p
        for i in range(N):
            if j == pivot:
                trial[i, j] = p * basis[i, j]
            else:
                trial[i, j] -= multiplier * basis[i, pivot]
    assert abs(trial.det()) == p * abs(basis.det())
    return trial


def qualifies(basis):
    G = basis.transpose() * basis
    rows = [",".join(map(str, row)) for row in G.tolist()]
    command = ("G=[" + ";".join(rows) + "];B=qflllgram(G);"
               f"print(qfminim(B~*G*B,{CAP},1,2)[1]>0);quit;\n")
    p = run(["gp", "-q", "-f"], input=command, text=True, capture_output=True, check=True)
    if p.stderr or p.stdout.strip() not in ("0", "1"):
        raise RuntimeError(p.stderr or p.stdout)
    return p.stdout.strip() == "1"


def satisfy(word, counts):
    return all(evaluate(word, lift_root(a, p, v), p ** v) == 0
               for (p, a), v in counts.items() if v)


def greedy(first_rational, menu):
    counts = Counter({SOURCE: 1})
    basis = impose(fmpz_mat([[int(i == j) for j in range(N)] for i in range(N)]), SOURCE, 0)
    assert qualifies(basis)
    transcript = []
    for pr in sorted(menu, key=lambda key: (key[0] != first_rational, key)):
        for _ in range(menu[pr]):
            tested = counts.copy()
            tested[pr] += 1
            trial = impose(basis, pr, counts[pr])
            yes = qualifies(trial)
            transcript.append((tested, yes))
            if not yes:
                break
            counts, basis = tested, trial
    return counts, basis, transcript


def main():
    total, profiles, menu = prime_menu()
    print(f"degree={N} cap={CAP} candidate profiles={total}; "
          f"after value-ideal divisibility={len(profiles)}; union prime ideals={len(menu)}")
    # Run all the adaptive queries before consulting the independent source ball.
    preferred = sorted(set(profiles.values()))
    trials = [(p, greedy(p, menu)) for p in preferred]
    rows = [(x, conjugate_norm(x)) for x in ball() if satisfy(x, {SOURCE: 1})]
    assert min(h[0] for _, h in rows) == CAP
    by_profile = Counter(h for _, h in rows)
    assert set(by_profile) == set(profiles)
    print("true shell:", sorted((profiles[h], k) for h, k in by_profile.items()),
          "(cofactor norm, signed words)")
    results = set()
    for p, (counts, terminal, transcript) in trials:
        for tested, yes in transcript:
            assert yes == any(satisfy(x, tested) for x, _ in rows)
        survivors = [(x, h) for x, h in rows if satisfy(x, counts)]
        index = abs(int(terminal.det()))
        assert survivors and all(isqrt(abs_norm(h)) == index for h in set(h for _, h in survivors))
        retained = {h for _, h in survivors}
        assert len(retained) == 1 and profiles[next(iter(retained))] == p
        results.update(retained)
        witness = next(x for x, h in survivors if h in profiles)
        assert satisfy(witness, counts) and sum(a*a for a in witness) == CAP
        accepted = sum(yes for _, yes in transcript)
        slots = [(j, val) for j, val in enumerate(witness) if val]
        print(f"first rational={p} cap-{CAP} queries={1+len(transcript)} "
              f"accepted extra primes={accepted} terminal ideal norm={index} "
              f"surviving signed generators={len(survivors)} witness={slots}")
    assert len(results) == 3


if __name__ == "__main__":
    main()
