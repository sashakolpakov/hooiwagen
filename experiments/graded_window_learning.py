"""Learn a divided difference on a physical energy shell over a prime field."""

from collections import Counter, defaultdict
from itertools import product
from math import comb, isqrt


class Basis:
    def __init__(self, prime):
        self.p = prime
        self.rows = {}

    def insert(self, row):
        rest = [v % self.p for v in row]
        coeff = [0] * len(self.rows)
        for pivot, (direction, representation) in sorted(self.rows.items()):
            scale = rest[pivot]
            if scale:
                rest = [(a - scale * b) % self.p for a, b in zip(rest, direction)]
                for i, b in enumerate(representation):
                    coeff[i] = (coeff[i] + scale * b) % self.p
        pivot = next((i for i, v in enumerate(rest) if v), None)
        if pivot is None:
            return False, tuple(coeff)
        inv = pow(rest[pivot], -1, self.p)
        self.rows[pivot] = (
            tuple(v * inv % self.p for v in rest),
            tuple(-v * inv % self.p for v in coeff) + (inv,),
        )
        return True, None


def multiply(v, matrix, width, p):
    out = [0] * width
    for a, direction in zip(v, matrix):
        if a:
            for j, b in enumerate(direction):
                out[j] += a * b
    return tuple(x % p for x in out)


class ShellLearner:
    def __init__(self, weights, p, budget, pilot=None, bias=1):
        self.weights, self.p, self.b = weights, p, budget
        self.n, self.bias = len(weights), bias % p
        self.pilot = pilot or (lambda i, a: 0)
        self.digits = range(-isqrt(budget), isqrt(budget) + 1)
        self.suffix = defaultdict(dict)
        self.prefix = defaultdict(list)
        self.prefix[0, 0] = [()]
        self.targets, self.cores = {}, {}
        self.witnesses = set()

    def target(self, word):
        if word not in self.targets:
            assert len(word) == self.n and sum(x * x for x in word) == self.b
            s = sum(a * x for a, x in zip(self.weights, word)) % self.p
            h = self.bias + sum(self.pilot(i, x) for i, x in enumerate(word))
            self.targets[word] = h * pow(s, -1, self.p) % self.p if s else 0
        return self.targets[word]

    def rebuild(self):
        for i in range(1, self.n):
            by_energy = defaultdict(list)
            for e in range(self.b + 1):
                for pref in self.prefix[i - 1, e]:
                    for a in self.digits:
                        if e + a * a <= self.b:
                            by_energy[e + a * a].append(pref + (a,))
            for e, extensions in by_energy.items():
                probes = self.suffix[i, e]
                old = self.prefix[i, e]
                basis, selected = Basis(self.p), []
                for pref in dict.fromkeys(old + extensions):
                    if basis.insert(tuple(self.target(pref + suf) for suf in probes))[
                        0
                    ]:
                        selected.append(pref)
                assert selected[: len(old)] == old
                self.prefix[i, e] = selected
                for pref in extensions:
                    grew, coords = basis.insert(
                        tuple(self.target(pref + suf) for suf in probes)
                    )
                    assert not grew
                    self.cores[pref] = coords

    def transitions(self, i, e):
        for a in self.digits:
            e1 = e + a * a
            if e1 <= self.b and (i + 1 < self.n or e1 == self.b):
                yield a, e1

    def matrix(self, i, e, a):
        if i + 1 == self.n:
            return [(self.target(pref + (a,)),) for pref in self.prefix[i, e]], 1
        return [self.cores[pref + (a,)] for pref in self.prefix[i, e]], len(
            self.prefix[i + 1, e + a * a]
        )

    def witness(self, mode):
        # Each node keeps a linear basis of reachable rows with actual prefixes.
        layers = {0: [((), (1, 0, 0, 1, 0, self.bias, 0))]}
        p = self.p
        for i in range(self.n):
            out = defaultdict(list)
            bases = defaultdict(lambda: Basis(p))
            for e, entries in layers.items():
                k = len(self.prefix[i, e])
                for a, e1 in self.transitions(i, e):
                    mat, width = self.matrix(i, e, a)
                    ds, dh = self.weights[i] * a % p, self.pilot(i, a) % p
                    for pref, row in entries:
                        v, sv, ssv = (
                            multiply(row[j * k : (j + 1) * k], mat, width, p)
                            for j in range(3)
                        )
                        one, s, h, sh = row[3 * k :]
                        ssv = tuple(
                            (x + 2 * ds * y + ds**2 * z) % p
                            for x, y, z in zip(ssv, sv, v)
                        )
                        sv = tuple((x + ds * y) % p for x, y in zip(sv, v))
                        sh = (sh + dh * s + ds * h + ds * dh * one) % p
                        h = (h + dh * one) % p
                        if i + 1 == self.n:
                            val = ssv[0] - sh if mode == "error" else h - sv[0]
                            if val % p:
                                return pref + (a,)
                        else:
                            new = v + sv + ssv + (one, (s + ds * one) % p, h, sh)
                            if bases[e1].insert(new)[0]:
                                out[e1].append((pref + (a,), new))
            layers = out
        return None

    def learn(self):
        while True:
            self.rebuild()
            word = self.witness("error")
            if word is None:
                return
            assert word not in self.witnesses
            self.witnesses.add(word)
            e = 0
            for i in range(1, self.n):
                e += word[i - 1] ** 2
                self.suffix[i, e][word[i:]] = None

    def columns(self, i, e, a, modulus):
        # Integer lifts of the F_p transition on (1,v,sv).
        mat, width = self.matrix(i, e, a)
        k, ds = len(mat), self.weights[i] * a % self.p
        cols = [{0: 1}]
        for j in range(width):
            cols.append({1 + t: mat[t][j] for t in range(k) if mat[t][j]})
        for j in range(width):
            col = {1 + k + t: mat[t][j] for t in range(k) if mat[t][j]}
            col.update(
                {1 + t: ds * mat[t][j] % modulus for t in range(k) if ds and mat[t][j]}
            )
            cols.append(col)
        return cols

    def count_table(self):
        """Lift an exact Boolean tensor to count over the integers."""
        assert self.bias == 1 and all(
            not self.pilot(i, a) for i in range(self.n) for a in self.digits
        )
        sizes = {0: 1}
        for i in range(self.n):
            out = Counter()
            for e, count in sizes.items():
                for _, e1 in self.transitions(i, e):
                    out[e1] += count
            sizes = out
        k, modulus = 1, self.p
        while modulus <= sizes.get(self.b, 0):
            k, modulus = k + 1, modulus * self.p
        deg = 2 * k - 1
        final = Counter()
        for j in range(k, deg + 1):
            for zeros in range(j + 1):
                final[(0,) * zeros + (2,) * (deg - zeros)] += (
                    comb(deg, j) * comb(j, zeros) * (-1) ** (j - zeros)
                )
        polys = {(self.n, self.b): final}
        for i in reversed(range(self.n)):
            for e in range(self.b + 1):
                result = Counter()
                for a, e1 in self.transitions(i, e):
                    poly = polys.get((i + 1, e1))
                    if not poly:
                        continue
                    cols = self.columns(i, e, a, modulus)
                    for monomial, coeff in poly.items():
                        terms = {(): coeff}
                        for j in monomial:
                            expanded = Counter()
                            for key, v in terms.items():
                                for row, entry in cols[j].items():
                                    expanded[tuple(sorted(key + (row,)))] += v * entry
                            terms = {
                                q: v % modulus
                                for q, v in expanded.items()
                                if v % modulus
                            }
                        result.update(terms)
                polys[i, e] = {q: v % modulus for q, v in result.items() if v % modulus}
        return modulus, polys

    def prefix_count(self, prefix, table):
        modulus, polys = table
        v, e = (1, 1, 0), 0
        for i, a in enumerate(prefix):
            if (a, e + a * a) not in self.transitions(i, e):
                return 0
            cols = self.columns(i, e, a, modulus)
            v = tuple(
                sum(v[t] * coef for t, coef in col.items()) % modulus for col in cols
            )
            e += a * a
        count = 0
        for key, coef in polys.get((len(prefix), e), {}).items():
            term = coef
            for t in key:
                term = term * v[t] % modulus
            count += term
        return count % modulus


def replay(weights, p, budget):
    trial = ShellLearner(weights, p, budget)
    trial.learn()
    table = trial.count_table()
    # Only the independent audit below enumerates full words.
    direct = Counter()
    for word in product(trial.digits, repeat=trial.n):
        if (
            sum(x * x for x in word) == budget
            and sum(x * a for x, a in zip(word, weights)) % p == 0
        ):
            for i in range(trial.n + 1):
                direct[word[:i]] += 1
    assert trial.prefix_count((), table) == direct[()]
    assert (trial.witness("marked") is not None) == bool(direct)
    for i in range(trial.n):
        for pref in (key for key in direct if len(key) == i):
            assert all(
                trial.prefix_count(pref + (a,), table) == direct[pref + (a,)]
                for a in trial.digits
            )
    print(
        f"p={p} n={trial.n} energy={budget} count={direct[()]} "
        f"counterexamples={len(trial.witnesses)} "
        f"max_rank={max(map(len, trial.prefix.values()))} modulus={table[0]}"
    )


if __name__ == "__main__":
    for energy in range(1, 6):
        replay([1, 2, 4, 8], 17, energy)
    replay([1, 1, 1, 1], 3, 4)
