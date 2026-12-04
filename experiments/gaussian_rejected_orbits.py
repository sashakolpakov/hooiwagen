"""Search exact native shells using foreign Gaussian lifts and rotation counts."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from math import isqrt

from folded_anchor_windows import energy, evaluate, native_basis
from gaussian_residue_list import ResidueList, first_residue_prime


def rotate(word):
    return (-word[-1], *word[:-1])


def foreign_pool(n, p, omega, cap):
    zero = (0,) * n
    pool = {zero}
    if cap >= 1:
        pool.update(tuple(sign * (i == j) for i in range(n))
                    for sign in (-1, 1) for j in range(n))
    rows = [word for word in native_basis(n, p, omega) if energy(word) > cap]
    decoders = {}
    for grade in range(2, (cap + 1) // 2 + 1):
        ell = first_residue_prime(n, grade)
        if ell not in decoders:
            decoders[ell] = ResidueList(n, ell)
        decoder = decoders[ell]
        digits = decoder.gaussian_digits(grade)
        for poly in {decoder.local_polynomial(row) for row in rows}:
            for root in decoder.residue_candidates(poly):
                if any(x not in digits for x in root):
                    continue
                word = tuple(digits[x][0] for x in root) + tuple(digits[x][1] for x in root)
                if energy(word) == grade and evaluate(word, omega, p):
                    pool.add(word)
    for word in tuple(pool):
        for _ in range(2 * n):
            word = rotate(word)
            pool.add(word)
    return sorted(pool), sum(d.work["base polynomials factored"] for d in decoders.values())


def pair_sums(pool, cap):
    represented = [set() for _ in range(cap + 1)]
    for i, a in enumerate(pool):
        for j in range(i, len(pool)):
            word = tuple(x + y for x, y in zip(a, pool[j], strict=True))
            grade = energy(word)
            if grade <= cap:
                represented[grade].add(word)
    return represented


class RotationCounts:
    def __init__(self, n, p, omega, modulus, width, cap):
        self.n = n
        self.modulus = modulus
        self.width = width
        self.zero = (0,) * width
        row = [(pow(omega, j, p) + p // 2) % p - p // 2 for j in range(n)]
        self.columns = [tuple(((-1) ** ((i + j) // n) * row[(i + j) % n]) % modulus
                              for j in range(width)) for i in range(n)]
        self.suffix = [None] * (n + 1)
        self.suffix[n] = [Counter() for _ in range(cap + 1)]
        self.suffix[n][0][self.zero] = 1
        max_score = [0] + [-1] * cap
        for i in reversed(range(n)):
            after = self.suffix[i + 1]
            before = [Counter() for _ in range(cap + 1)]
            score = [-1] * (cap + 1)
            for e in range(cap + 1):
                for d in range(-isqrt(e), isqrt(e) + 1):
                    rest = e - d * d
                    if max_score[rest] >= 0:
                        score[e] = max(score[e], abs(d * row[i]) + max_score[rest])
                    offset = tuple(d * x % modulus for x in self.columns[i])
                    for key, count in after[rest].items():
                        new_key = tuple((s + t) % modulus for s, t in zip(offset, key))
                        before[e][new_key] += count
            max_score = score
            self.suffix[i] = before
        self.legal = [{p * k % modulus for k in range(-(bound // p), bound // p + 1)}
                      if bound >= 0 else set() for bound in max_score]

    def key(self, word):
        return tuple(sum(x * col[j] for x, col in zip(word, self.columns)) % self.modulus
                     for j in range(self.width))

    def list_gaps(self, grade, key, represented):
        """Subtract the represented-prefix count at every descent."""
        def visit(prefix, rest, target, known):
            i = len(prefix)
            count = self.suffix[i][rest][target] - len(known)
            if count == 0:
                return
            assert count > 0
            if i == self.n:
                assert count == 1 and rest == 0 and target == self.zero
                yield prefix
                return
            children = defaultdict(list)
            for word in known:
                children[word[i]].append(word)
            for digit in range(-isqrt(rest), isqrt(rest) + 1):
                new_target = tuple((a - digit * b) % self.modulus
                                   for a, b in zip(target, self.columns[i]))
                yield from visit((*prefix, digit), rest - digit * digit,
                                 new_target, children[digit])

        yield from visit((), grade, key, represented)


def permits_half_turn(edges, n, modulus):
    """A native orbit on these edges must have an n-step walk to its negative."""
    if not edges:
        return False
    adjacent = defaultdict(set)
    for key in edges:
        adjacent[key[:-1]].add(key[1:])

    @cache
    def destinations(vertex, steps):
        if steps == 0:
            return {vertex}
        result = set()
        for neighbor in adjacent.get(vertex, ()):
            result.update(destinations(neighbor, steps - 1))
        return result

    return any(tuple(-x % modulus for x in vertex) in destinations(vertex, n)
               for vertex in adjacent)


def complete_grade(tables, grade, represented, p, omega, limit):
    n = tables.n
    buckets = defaultdict(list)
    hits = set()
    for word in represented:
        if not evaluate(word, omega, p):
            hits.add(word)
        buckets[tables.key(word)].append(word)
    legal = tables.legal[grade]
    gaps = {}
    for key, total in tables.suffix[0][grade].items():
        if all(x in legal for x in key):
            missing = total - len(buckets[key])
            assert missing >= 0
            if missing:
                gaps[key] = missing
    mass = sum(gaps.values())
    result = {"gap": mass, "threshold": None, "listed": 0}
    if mass < 2 * n:
        return hits, result
    for threshold in sorted({0} | {h for h in gaps.values() if h <= limit}):
        heavy = [key for key, count in gaps.items() if count > threshold]
        if permits_half_turn(heavy, n, tables.modulus):
            continue
        result["threshold"] = threshold
        for key, count in gaps.items():
            if count <= threshold:
                for word in tables.list_gaps(grade, key, buckets[key]):
                    result["listed"] += 1
                    if evaluate(word, omega, p):
                        continue
                    for _ in range(2 * n):
                        hits.add(word)
                        word = rotate(word)
        return hits, result
    return None, result


def run(n, p, omega, cap, expected_min, expected_count):
    pool, factors = foreign_pool(n, p, omega, cap)
    represented = pair_sums(pool, cap)
    assert all(rotate(word) in bucket for bucket in represented for word in bucket)
    settings = [(1, 1, 0), (13, 1, 0), (13, 2, 0), (13, 3, 32)]
    tables = {}
    print("instance", n, p, omega, "cap", cap, "polynomials", factors,
          "pool by grade", dict(sorted(Counter(map(energy, pool)).items())))
    for e in range(1, cap + 1):
        for modulus, width, limit in settings:
            key = modulus, width
            if key not in tables:
                tables[key] = RotationCounts(n, p, omega, modulus, width, cap)
            hits, report = complete_grade(tables[key], e, represented[e], p, omega, limit)
            if hits is None:
                continue
            ambient = sum(tables[key].suffix[0][e].values())
            print("grade", e, "covered/ambient", (len(represented[e]), ambient),
                  "modulus,width", key, report, "native", len(hits))
            if hits:
                print("witness", min(hits))
                assert (e, len(hits)) == (expected_min, expected_count)
                assert all(energy(f) == e and evaluate(f, omega, p) == 0 for f in hits)
                return
            break
        else:
            raise AssertionError(f"no priced certificate at grade {e}")
    raise AssertionError("no verified native word before cap")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=int, choices=(97, 241, 337, 1153))
    args = parser.parse_args()
    for fixture in ((8, 97, 8, 4, 4, 16), (8, 241, 44, 5, 5, 16),
                    (8, 337, 191, 6, 6, 16), (16, 1153, 194, 4, 4, 32)):
        if args.fixture is None or fixture[1] == args.fixture:
            run(*fixture)
