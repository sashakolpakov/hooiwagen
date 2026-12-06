"""Read physical site choices from a prime-power lift of a binary residue window."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from random import Random


def alphabet(c):
    return ((0, 1), (1, 3), (7, 4), (c, 6))


@dataclass
class Work:
    queries: int = 0
    tests: int = 0
    compiled: int = 0
    suffixes: int = 0


class LiftedWindow:
    """The binary interval is smaller than the original circle, so each lookup is unique."""

    def __init__(self, sites, p, ell, exponent):
        self.sites = tuple(sites)
        self.p = p
        self.ell = ell
        self.exponent = exponent
        self.modulus = ell**exponent
        self.base = {2: 1, 3: 7}[ell]
        self.inverse = pow(self.base, -1, p)
        self.size = 1 << len(sites)
        assert self.size <= p and min(sites) > 7
        self.factors = []
        for j, c in enumerate(sites):
            choices = []
            for digit, count in alphabet(c):
                coefficient = count - int(digit in (0, self.base))
                assert coefficient % ell == 0
                if coefficient % self.modulus:
                    choices.append((digit << j, coefficient % self.modulus))
            self.factors.append(choices)
        self.tables = {}
        self.work = Work()

    def table(self, prefix):
        if prefix not in self.tables:
            forced = (1 << prefix) - 1
            records = [(0, forced, 1)]
            for size in range(1, min(self.exponent, len(self.sites) - prefix + 1)):
                for exceptional in combinations(range(prefix, len(self.sites)), size):
                    holes = forced | sum(1 << j for j in exceptional)
                    for levels in product(*(self.factors[j] for j in exceptional)):
                        offset = 0
                        coefficient = 1
                        for value, weight in levels:
                            offset += value
                            coefficient = coefficient * weight % self.modulus
                        if coefficient:
                            records.append((offset * self.inverse % self.p, holes, coefficient))
            self.tables[prefix] = records
            self.work.compiled += len(records)
            self.work.suffixes += 1
        return self.tables[prefix]

    def count(self, prefix, target):
        records = self.table(prefix)
        normalized = target * self.inverse % self.p
        total = 0
        for shift, holes, coefficient in records:
            register = (normalized - shift) % self.p
            if register < self.size and register & holes == 0:
                total += coefficient
        self.work.queries += 1
        self.work.tests += len(records)
        return total % self.modulus

    def read(self, target):
        initial = self.count(0, target)
        if not initial:
            raise ValueError("a nonzero leading count is required")
        path = [(target, initial)]
        word = []
        for j, c in enumerate(self.sites):
            required = target
            children = []
            for digit, weight in alphabet(c):
                residual = (required - (digit << j)) % self.p
                child = self.count(j + 1, residual)
                children.append((digit, weight, residual, child))
            assert sum(weight * child for _, weight, _, child in children) % self.modulus == path[-1][1]
            digit, _, target, child = next(record for record in children
                                          if (record[1]*record[3]) % self.modulus)
            # For duplicated site values take microchoice zero. This is an actual
            # original record, independently of the total number of completions.
            word.append(digit)
            path.append((target,child))
        assert path[-1] == (0,1)
        return word, path


class IntegerCarryAudit:
    """Independent integer reference, using the raw carries of physical digit sums."""

    def __init__(self, sites, p):
        self.sites = tuple(sites)
        self.p = p
        self.lifts = 0
        self.transitions = 0

    def count(self, prefix, target):
        suffix = self.sites[prefix:]
        normalized = target * pow(1 << prefix, -1, self.p) % self.p
        bound = sum(c << j for j,c in enumerate(suffix))
        total = 0
        for raw in range(normalized, bound+1, self.p):
            self.lifts += 1
            state = {0: 1}
            for j,c in enumerate(suffix):
                bit = (raw >> j) & 1
                next_state = Counter()
                for carry, value in state.items():
                    for digit, weight in alphabet(c):
                        self.transitions += 1
                        delta = carry + digit - bit
                        if delta % 2 == 0:
                            next_state[delta // 2] += value * weight
                state = next_state
            total += state.get(raw >> len(suffix),0)
        return total


def small_audit():
    p, sites = 127, [8,21,13,26,19,11]
    n = len(sites)
    truth = [[0]*p for _ in range(n+1)]
    truth[-1][0] = 1
    for j in range(n-1,-1,-1):
        for residual, count in enumerate(truth[j+1]):
            if count:
                for digit,weight in alphabet(sites[j]):
                    truth[j][(residual+(digit << j)) % p] += weight*count
    assert sum(truth[0]) == 14**n
    queries = tests = 0
    for ell in (2,3):
        for exponent in (1,2,3):
            source = LiftedWindow(sites,p,ell,exponent)
            for j in range(n+1):
                for target in range(p):
                    assert source.count(j,target) == truth[j][target] % source.modulus
            queries += source.work.queries
            tests += source.work.tests
    print(f"small n={n}, p={p}: {queries} interval counts at 2,4,8 and 3,9,27 "
          f"against every exact suffix, {tests} binary-register tests")


def large_audit():
    n, p = 60, (1 << 61)-1
    sites_rng, target_rng = Random(710927), Random(190531)
    sites = [sites_rng.randint(8,26) for _ in range(n)]
    bases = [LiftedWindow(sites,p,2,1),LiftedWindow(sites,p,3,1)]
    lifts = [LiftedWindow(sites,p,2,2),LiftedWindow(sites,p,3,2)]

    for trial in range(1,10001):
        target = target_rng.randrange(p)
        base_counts = [window.count(0,target) for window in bases]
        if any(base_counts):
            continue
        residues = [window.count(0,target) for window in lifts]
        if all(residues):
            break
    else:
        raise AssertionError("fixed trial menu exhausted")

    print(f"large n={n}, p=2^61−1: trial {trial}, target {target}, "
          f"base counts {base_counts}, lifts mod 4 and 9 = {residues}")
    print("  base search work (queries, register tests):",
          [(w.work.queries,w.work.tests) for w in bases])
    print("  lift search work (queries, register tests):",
          [(w.work.queries,w.work.tests) for w in lifts])

    # The integer reference is first invoked after the target was selected.
    audit = IntegerCarryAudit(sites,p)
    exact = audit.count(0,target)
    assert [exact % w.modulus for w in lifts] == residues
    assert [exact % w.modulus for w in bases] == base_counts
    print(f"  independent integer count {exact}")
    words = []
    for window in lifts:
        before = window.work.queries,window.work.tests
        word,path = window.read(target)
        assert sum(d << j for j,d in enumerate(word)) % p == target
        for j,(residual,child) in enumerate(path):
            assert audit.count(j,residual) % window.modulus == child
        words.append(word)
        print(f"  mod {window.modulus} word (site 0 first, microchoice 0 per digit) {word}")
        print(f"    read queries {window.work.queries-before[0]}, "
              f"register tests {window.work.tests-before[1]}, "
              f"compiled records {window.work.compiled} for {window.work.suffixes} suffixes")
    print(f"  {len({tuple(w) for w in words})} distinct physical digit words; "
          f"verified both full 61-node paths, {audit.lifts} raw lifts, "
          f"{audit.transitions} integer carry transitions")


if __name__ == "__main__":
    small_audit()
    large_audit()
