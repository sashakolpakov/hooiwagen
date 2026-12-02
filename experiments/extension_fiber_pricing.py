"""Input-only symmetric-shell / half-dimensional affine-CVP replay.

    python3 experiments/extension_fiber_pricing.py

For R=Z[X]/(X^n+1), P=(p,X-omega), write x=a(X^2)+X*b(X^2).
The input is only (n,p,omega). No saved vector, minimum, or p-sized table is
used. Budgets 1,...,6 are tried in order. Every NO below the first witness is
exhaustive for that budget, not a failed LLL/CVP heuristic.

Pure child points have a(omega^2)=0. For mixed points, an X rotation makes
q(b)<=q(a); enumerate b's integer squared-energy shells 1,2,3 up to signed
child-root rotation and price a(omega^2)=-omega*b(omega^2) exactly. One priced
representative covers ALL 2m root-equivalent labels: rotate a and b together.

For correction cap <=3, direct bounded lookup suffices. For caps 4,5,6,
MITM uses respectively (2,2), (2,3), (3,3) signed DISTINCT-coordinate unit
halves. This is complete: any integer word of squared norm <=6 has entries
0,+/-1,+/-2, and its unit copies can be divided into those two capacities,
placing the two copies of a +/-2 entry in different halves. Actual combined
squared norm is checked, so overlaps and cancellation create no false hit.

Worst case: sum_{j<=3} 2^j binom(m,j) stored half-vectors, O(m^3) words;
O(m^2) shell-orbit targets, each price O(m^3 + matching-pair checks). This is
a FIXED CAP replay, not a quasipolynomial algorithm for growing energy caps.
Even allowing all hash collisions, each price checks at most O(m^6) pairs,
so the declared fixed-cap procedure has O(m^8) worst-case arithmetic work.
"""

from itertools import combinations, product
from math import comb
from time import perf_counter

MAX_CAP = 6


def prime64(p):
    """Deterministic Miller--Rabin on unsigned 64-bit inputs."""
    if p < 2 or p >= 1 << 64:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if p % q == 0:
            return p == q
    d, s = p - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % p == 0:
            continue
        x = pow(a % p, d, p)
        if x in (1, p - 1):
            continue
        for _ in range(s - 1):
            x = x*x % p
            if x == p - 1:
                break
        else:
            return False
    return True


def rotate(code, m):
    """Multiply a sparse signed-unit word by Y modulo Y^m+1."""
    last = code[-1] if code and abs(code[-1]) == m else None
    front = (() if last is None else ((-1 if last > 0 else 1),))
    return front + tuple((v + 1 if v > 0 else v - 1)
                         for v in (code if last is None else code[:-1]))


def dense_sum(a, b, m):
    result = [0]*m
    for v in a + b:
        result[abs(v)-1] += 1 if v > 0 else -1
    return tuple(result)


def pair_energy(a, b):
    """Exact squared norm of the combined integer point, without a dense copy."""
    i = j = dot = 0
    while i < len(a) and j < len(b):
        x, y = abs(a[i]), abs(b[j])
        if x == y:
            dot += 1 if (a[i] > 0) == (b[j] > 0) else -1
            i += 1
            j += 1
        elif x < y:
            i += 1
        else:
            j += 1
    return len(a) + len(b) + 2*dot


class BoundedCVP:
    def __init__(self, m, p, eta):
        self.m, self.p, self.eta = m, p, eta
        self.powers = tuple(pow(eta, j, p) for j in range(m))
        self.shells = [[] for _ in range(4)]
        self.shells[0] = [((), 0)]
        for energy in range(1, 4):
            for positions in combinations(range(m), energy):
                for signs in product((-1, 1), repeat=energy):
                    code = tuple(sign*(i+1) for i, sign in zip(positions, signs))
                    value = sum(sign*self.powers[i]
                                for i, sign in zip(positions, signs)) % p
                    self.shells[energy].append((code, value))
        self.points, self.tables = [], []
        points, table = [], {}
        for shell in self.shells:
            for code, value in shell:
                points.append((code, value))
                table.setdefault(value, []).append(code)
            self.points.append(tuple(points))
            self.tables.append({value: tuple(codes) for value, codes in table.items()})
        self.calls = self.left_scans = self.pair_checks = 0

    def price(self, target, cap):
        """Return a NONZERO integral correction of energy <=cap, or exact NO."""
        assert 0 <= cap <= MAX_CAP
        self.calls += 1
        if cap <= 3:
            for code in self.tables[cap].get(target, ()):
                self.pair_checks += 1
                if code:
                    return dense_sum(code, (), self.m)
            return None
        left, right = cap // 2, (cap + 1) // 2
        table = self.tables[right]
        for a, value in self.points[left]:
            self.left_scans += 1
            for b in table.get((target - value) % self.p, ()):
                self.pair_checks += 1
                energy = pair_energy(a, b)
                if 0 < energy <= cap:
                    return dense_sum(a, b, self.m)
        return None

    def orbit_representatives(self, energy):
        """Each exact shell is partitioned, not sampled, into all 2m-point orbits."""
        seen, representatives = set(), []
        for code, value in self.shells[energy]:
            if code in seen:
                continue
            representatives.append((code, value))
            current, label = code, value
            orbit = set()
            for _ in range(2*self.m):
                assert current not in orbit
                orbit.add(current)
                assert sum((1 if v > 0 else -1)*self.powers[abs(v)-1]
                           for v in current) % self.p == label
                current = rotate(current, self.m)
                label = label*self.eta % self.p
            assert current == code and label == value
            assert not (seen & orbit)
            seen.update(orbit)
        assert len(seen) == 2**energy*comb(self.m, energy)
        assert len(representatives)*(2*self.m) == len(seen)
        return representatives


def evaluate(word, root, p):
    result = 0
    for coefficient in reversed(word):
        result = (result*root + coefficient) % p
    return result


def energy(word):
    return sum(v*v for v in word)


def format_word(word):
    return [(j, c) for j, c in enumerate(word) if c]


def verify_small():
    """Every cap/target against independent dense brute force, including +/-2."""
    m, p, eta = 3, 13, 4  # This validation needs no cyclotomic root assumption.
    cvp = BoundedCVP(m, p, eta)
    truth = [[False]*p for _ in range(MAX_CAP + 1)]
    for word in product(range(-2, 3), repeat=m):
        q = energy(word)
        if 0 < q <= MAX_CAP:
            value = evaluate(word, eta, p)
            for cap in range(q, MAX_CAP + 1):
                truth[cap][value] = True
    for cap in range(MAX_CAP + 1):
        for target in range(p):
            answer = cvp.price(target, cap)
            assert (answer is not None) == truth[cap][target]
            if answer is not None:
                assert 0 < energy(answer) <= cap
                assert evaluate(answer, eta, p) == target
    print('PASS independent dense CVP cross-check: 91 cap/target queries')


def replay(n, p, omega):
    started = perf_counter()
    assert n >= 4 and n & (n - 1) == 0
    assert prime64(p) and (p - 1) % (2*n) == 0
    assert pow(omega, n, p) == p - 1
    m, eta = n // 2, omega*omega % p
    cvp = BoundedCVP(m, p, eta)
    reps = {}
    initialization = perf_counter() - started
    records, answer = [], None
    for budget in range(1, MAX_CAP + 1):
        phase = perf_counter()
        before = cvp.calls, cvp.left_scans, cvp.pair_checks
        # Axis/pure child first; this explicitly forbids the zero point.
        a = cvp.price(0, budget)
        shell_queries = {}
        if a is not None:
            answer = (a, (0,)*m, 'pure', 0)
        else:
            for shell in range(1, min(3, budget//2) + 1):
                if shell not in reps:
                    reps[shell] = cvp.orbit_representatives(shell)
                shell_queries[shell] = 0
                for code, value in reps[shell]:
                    shell_queries[shell] += 1
                    target = -omega*value % p
                    a = cvp.price(target, budget - shell)
                    if a is not None:
                        b = dense_sum(code, (), m)
                        answer = (a, b, 'mixed', shell)
                        break
                if answer is not None:
                    break
        calls = cvp.calls - before[0]
        scans = cvp.left_scans - before[1]
        checks = cvp.pair_checks - before[2]
        record = (budget, calls, shell_queries, scans, checks)
        records.append(record)
        print(f'n={n} B={budget}: {"HIT" if answer else "exact NO"}; '
              f'prices={calls} (pure=1, shell reps={shell_queries}), '
              f'root-equivalent mixed targets={2*m*sum(shell_queries.values())}, '
              f'MITM left scans={scans}, pair checks={checks}, '
              f'seconds={perf_counter()-phase:.3f}', flush=True)
        if answer is not None:
            break
    assert answer is not None, 'No witness found through the declared cap 6.'
    a, b, kind, shell = answer
    word = tuple(v for pair in zip(a, b) for v in pair)
    q = energy(word)
    assert q == budget and any(word) and evaluate(word, omega, p) == 0
    assert evaluate(a, eta, p) == -omega*evaluate(b, eta, p) % p
    # Verify every one of the transported root-equivalent corrections exactly.
    rotated_a, rotated_b = a, b
    for _ in range(2*m):
        transported = tuple(v for pair in zip(rotated_a, rotated_b) for v in pair)
        assert energy(transported) == q and evaluate(transported, omega, p) == 0
        rotated_a = (-rotated_a[-1],) + rotated_a[:-1]
        rotated_b = (-rotated_b[-1],) + rotated_b[:-1]
    assert (rotated_a, rotated_b) == (a, b)
    rotated_word = word
    for _ in range(2*n):
        assert energy(rotated_word) == q
        assert evaluate(rotated_word, omega, p) == 0
        rotated_word = (-rotated_word[-1],) + rotated_word[:-1]
    assert rotated_word == word
    worst_prices = sum(1 + sum(2**s*comb(m, s)//(2*m)
                              for s in range(1, min(3, cap//2) + 1))
                       for cap in range(1, MAX_CAP + 1))
    print(f'PASS n={n}, p={p}, omega={omega}: minimum={q}, '
          f'kind={kind}, lower energies=({energy(a)},{energy(b)}), '
          f'witness={format_word(word)}', flush=True)
    print(f'  half points={len(cvp.points[3])}, priced targets={cvp.calls}, '
          f'initialization={initialization:.3f}s, '
          f'total={perf_counter()-started:.3f}s; cap={MAX_CAP}; '
          f'worst-case prices through cap={worst_prices}; '
          f'child/native root transports checked={2*m}/{2*n}', flush=True)
    return q, records


if __name__ == '__main__':
    verify_small()
    replay(64, 67073, 1266)
    replay(128, 4294968833, 3579871529)
