"""Reprice a native grade after a Laurent identity fixes a short physical row.

The production tables have keys (energy, bounded score, small residue).
Their payloads are evaluations at a deterministically sufficient set of points
and linear physical digit marks. The independent physical-ball audit runs last.
The fixture and the score seed were selected during exploratory testing.
"""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import isqrt
from random import Random

import numpy as np
from flint import fmpz_mat

from folded_anchor_windows import native_basis


N, P, ROOT, M, FIELD = 8, 353, 304, 19, 65537
RAW = tuple((pow(ROOT, i, P) + P // 2) % P - P // 2 for i in range(N))
generator = Random(8)
SCORE = tuple(generator.randint(-4, 4) for _ in range(N))


def scalar(a, x):
    return sum(u * v for u, v in zip(a, x))


def norm(x):
    return scalar(x, x)


def reduce_row(row, basis):
    row = row.copy() % FIELD
    for j, vector in basis.items():
        if row[j]:
            row = (row - row[j] * vector) % FIELD
    return row


def insert(row, basis):
    row = reduce_row(row, basis)
    nz = np.flatnonzero(row)
    if len(nz):
        j = int(nz[0])
        basis[j] = row * pow(int(row[j]), -1, FIELD) % FIELD


def center(a):
    return int((int(a) + FIELD // 2) % FIELD - FIELD // 2)


class Search:
    def __init__(self, cap):
        self.cap = cap
        # For every attainable remainder r, exponent (V-r)/M is floor(V/M).
        h = isqrt(cap * norm(RAW))
        self.points = range(1, h // M - ((-h) // M) + 2)
        assert self.points[-1] < FIELD
        self.work = Counter()

    @cache
    def monomial(self, exponent):
        return np.array([pow(z, exponent, FIELD) for z in self.points],
                        dtype=np.int64)

    @cache
    def table(self, cut=None):
        if cut is None:
            indices = ()
        else:
            indices = tuple(i for i, a in enumerate(cut[0]) if a)
        blocks = ([indices] if indices else []) + [(i,) for i in range(N)
                                                   if i not in indices]
        shape = (N + 1, len(self.points))
        one = np.zeros(shape, dtype=np.int64)
        one[0] = 1
        layer = {(0, 0, 0): one}
        for block in blocks:
            moves = []
            bound = isqrt(self.cap)
            for values in product(range(-bound, bound + 1), repeat=len(block)):
                energy = norm(values)
                if energy > self.cap:
                    continue
                if block == indices and sum(cut[0][i] * x for i, x in
                                            zip(block, values)) != cut[1]:
                    continue
                score = sum(SCORE[i] * x for i, x in zip(block, values))
                raw = sum(RAW[i] * x for i, x in zip(block, values))
                moves.append((energy, score, raw, tuple(zip(block, values))))
            new = {}
            for (e, s, r), payload in layer.items():
                for extra, gain, shift, digits in moves:
                    if e + extra > self.cap:
                        continue
                    carry, residue = divmod(r + shift, M)
                    key = (e + extra, s + gain, residue)
                    value = payload * self.monomial(carry)
                    for i, x in digits:
                        value[i + 1] += x * value[0]
                    if key in new:
                        new[key] += value
                    else:
                        new[key] = value
                    self.work["digit/block transitions"] += 1
            for value in new.values():
                value %= FIELD
            self.work["sum of DP layer sizes"] += len(new)
            self.work["peak states in one layer"] = max(
                self.work["peak states in one layer"], len(new))
            layer = new
        self.work["full transfer builds"] += 1
        return layer

    def equations(self, table, e, s, c, use_prior=True):
        exponent, residue = divmod(c, M)
        values = table.get((e, s, residue))
        if values is None:
            return None
        prior = {}
        if use_prior:
            for (grade, score, r), rows in table.items():
                if grade == e and r == residue and score < s:
                    for row in rows:
                        insert(row, prior)
        # Tagged expressions H_0=1, H_i=x_i and delta=1 refer only to
        # the target coefficient, under the first singleton score hypothesis.
        equations = {}
        tags = np.eye(N + 1, dtype=np.int64)
        tagged_basis = {}
        for row, tag in [(self.monomial(exponent), tags[-1]),
                         (values[0], tags[-1]), *zip(values[1:], tags[:-1])]:
            v = np.concatenate((reduce_row(row, prior), tag))
            v = reduce_row(v, tagged_basis)
            nz = np.flatnonzero(v[:len(self.points)])
            if len(nz):
                j = int(nz[0])
                tagged_basis[j] = v * pow(int(v[j]), -1, FIELD) % FIELD
            else:
                insert(v[len(self.points):], equations)
        intrinsic_rank = len(equations)
        for form, b in ((SCORE, s), (RAW, c)):
            insert(np.array([*form, -b], dtype=np.int64), equations)
        if N in equations:  # inconsistent singleton hypothesis
            return None
        return equations, intrinsic_rank, len(prior), int(values[0, 0])

    @staticmethod
    def reading(a, equations):
        r = reduce_row(np.array([*a, 0], dtype=np.int64), equations)
        return None if np.any(r[:-1]) else center(r[-1])

    def verify(self, data, e, s, c):
        if data is None or len(data[0]) != N:
            return None
        x = tuple(self.reading(a, data[0]) for a in np.eye(N, dtype=np.int64))
        return x if norm(x) == e and scalar(RAW, x) == c and scalar(SCORE, x) == s else None

    def cuts(self, equations, e):
        for count in (1, 2):
            for I in combinations(range(N), count):
                for signs in product((-1, 1), repeat=count - 1):
                    a = [0] * N
                    for i, x in zip(I, (1, *signs)):
                        a[i] = x
                    b = self.reading(a, equations)
                    if b is not None and b * b <= count * e:
                        yield tuple(a), b

    def solve(self):
        original = self.table()
        for e in range(1, self.cap + 1):
            jmax = isqrt(e * norm(RAW)) // P
            for s in sorted({s for grade, s, _ in original if grade == e}):
                for j in range(-jmax, jmax + 1):
                    c = j * P
                    if (e, s, c % M) not in original:
                        continue
                    self.work["nonempty score/carry trials"] += 1
                    initial = self.equations(original, e, s, c)
                    if initial is None:
                        continue
                    found = self.verify(initial, e, s, c)
                    if found is not None:
                        return e, s, c, found, None, initial, initial
                    if len(initial[0]) == N:
                        # The complete singleton equations gave an infeasible word.
                        continue
                    unassisted = self.equations(original, e, s, c, use_prior=False)
                    if unassisted is None or len(unassisted[0]) == len(initial[0]):
                        continue
                    for cut in self.cuts(initial[0], e):
                        # This menu renews only with rows supplied by earlier scores.
                        if self.reading(cut[0], unassisted[0]) is not None:
                            continue
                        self.work["restricted score/carry trials"] += 1
                        child = self.equations(self.table(cut), e, s, c)
                        found = self.verify(child, e, s, c)
                        if found is not None and scalar(cut[0], found) == cut[1]:
                            return e, s, c, found, cut, initial, child
        raise AssertionError("menu did not return a native word")


def audit(cap, found, cut):
    native = []
    selected = []
    physical = 0
    e, s, c, f = found
    def visit(x, energy, score, raw):
        nonlocal physical
        i = len(x)
        if i == N:
            if energy:
                physical += 1
                if raw % P == 0:
                    native.append((energy, score, x))
                if (energy, score, raw % M) == (e, s, c % M):
                    selected.append((raw, x))
            return
        bound = isqrt(cap - energy)
        for a in range(-bound, bound + 1):
            visit((*x, a), energy + a*a, score + a*SCORE[i], raw + a*RAW[i])
    visit((), 0, 0, 0)
    minima = [(score, x) for energy, score, x in native
              if energy == min(row[0] for row in native)]
    assert e == min(row[0] for row in native)
    assert [x for score, x in minima if score == min(y[0] for y in minima)] == [f]
    retained = sum(scalar(cut[0], x) == cut[1] for _, x in selected)
    print(f"independent audit: {physical} positive words, {len(minima)} minima; "
          f"{len(selected)} records in winning original small-residue bin, {retained} after cut")


def main():
    A = fmpz_mat(native_basis(N, P, ROOT)).lll(delta=.75)
    cap = min(norm(tuple(map(int, row))) for row in A.tolist())
    search = Search(cap)
    e, s, c, f, cut, initial, renewed = search.solve()
    assert cut is not None
    raw_only = search.equations(search.table(), e, s, c, use_prior=False)
    alternatives = list(search.cuts(initial[0], e))
    assert alternatives == [cut] and search.reading(cut[0], raw_only[0]) is None
    # Every pair projection over the whole coefficient field can be tested
    # without searching for slopes. Inspect the free part of each digit.
    ambient = []
    basis = np.eye(N + 1, dtype=np.int64)
    for digit in basis[:N]:
        rem = reduce_row(digit, initial[0])
        assert np.any(rem[:-1])     # no coordinate alone was determined
        ambient.append(rem)
    lines = []
    for i, j in combinations(range(N), 2):
        left, right = ambient[i], ambient[j]
        pivot = int(np.flatnonzero(left[:-1])[0])
        slope = int(right[pivot]) * pow(int(left[pivot]), -1, FIELD) % FIELD
        rest = (right - slope * left) % FIELD
        if not np.any(rest[:-1]):
            lines.append((i, j, center(slope), center(rest[-1])))
    assert lines == [(1, 3, 1, 1)]
    print("all 28 unrestricted pair projections: exactly one line "
          "(x3 = x1 + 1); no pinned digits")
    assert len(initial[0]) == 6 and len(renewed[0]) == N
    print(f"n={N}, p={P}, omega={ROOT}, .75 LLL cap={cap}, M={M}, weights={SCORE}")
    print(f"grade={e}, score={s}, raw target={c}; word={f}; cut={cut}")
    print(f"degree-zero ranks without prior, with prior, with score and raw, after renewal: "
          f"{raw_only[1]}, {initial[1]}, {len(initial[0])}, {len(renewed[0])}")
    print(f"prior rank={initial[2]}, unconditioned record count={initial[3]}, "
          f"renewed count={renewed[3]}, evaluation points={len(search.points)}")
    print(dict(search.work))
    audit(cap, (e, s, c, f), cut)


if __name__ == "__main__":
    main()
