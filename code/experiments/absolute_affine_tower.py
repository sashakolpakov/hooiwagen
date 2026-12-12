"""Two absolute local readings on the native coefficient lattice at p=1153.

Run python3 experiments/absolute_affine_tower.py. Two rounded transfers
generate the candidate readings; the original prime is kept in every fiber.
The final full-shell audit runs after the first occupied source is prepared.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import isqrt

N, P, OMEGA = 16, 1153, 194
ROOT_WINDOW = 3 * N * N - 1, N
CHILD_WINDOW = 2 * N * N - 1, N - 1


def norm(x):
    return sum(t * t for t in x)


def interleave(a, b):
    return tuple(t for xy in zip(a, b, strict=True) for t in xy)


def multiply(x, y):
    n = len(x)
    out = [0] * n
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            k = i + j
            out[k % n] += u * v * (1 if k < n else -1)
    return tuple(out)


def conjugate(x):
    return (x[0],) + tuple(-v for v in reversed(x[1:]))


def power(x, e):
    result = (1,) + (0,) * (len(x) - 1)
    while e:
        if e & 1:
            result = multiply(result, x)
        x = multiply(x, x)
        e //= 2
    return result


class Place:
    """O/(pi^t), with pi=1+Y^(m/4)+Y^(3m/4), pi*bar(pi)=3."""

    def __init__(self, m, t):
        self.m, self.t, self.mod = m, t, 3**t
        self.f = m // 2
        c, mod = 1, 3
        for _ in range(1, t):
            digit = (-(c * c + 2) // mod * pow(2 * c, -1, 3)) % 3
            c += mod * digit
            mod *= 3
        assert (c * c + 2) % self.mod == 0 and c % 3 == 1
        self.c = c
        basis = [(1,) + (0,) * (self.f - 1)]
        for _ in range(1, m):
            v = basis[-1]
            new = [v[-1]] + list(v[:-1])
            new[self.f // 2] -= c * v[-1]
            basis.append(tuple(x % self.mod for x in new))
        self.basis = basis
        pi = tuple(int(i in (0, m // 4, 3 * m // 4)) for i in range(m))
        self.pi_power = power(pi, t)
        self.zero = (0,) * self.f
        assert multiply(self.pi_power, conjugate(self.pi_power)) == (self.mod,) + (
            0,
        ) * (m - 1)
        assert self.label(self.pi_power) == self.zero

    def label(self, word):
        return tuple(
            sum(c * v[i] for c, v in zip(word, self.basis, strict=True)) % self.mod
            for i in range(self.f)
        )

    def step(self, reading, digit, j):
        return tuple(
            (u + digit * v) % self.mod
            for u, v in zip(reading, self.basis[j], strict=True)
        )

    def decode(self, reading):
        # Projection lattice pi^t O has an orthogonal Z-basis of length 3^(t/2).
        # A canonical section of the local ring gives an integral representative.
        lift = reading + (0,) * (self.m - self.f)
        nums = multiply(lift, conjugate(self.pi_power))
        near = tuple((2 * x + self.mod) // (2 * self.mod) for x in nums)
        adjust = multiply(self.pi_power, near)
        word = tuple(x - y for x, y in zip(lift, adjust, strict=True))
        assert self.label(word) == reading
        return word


@cache
def certified_place(m, cap):
    # Kernel of the entire read has covolume p * 3^(t*m/2) in physical
    # dimension 2m. Free native m-lane has covolume p, quotient has
    # covolume 3^(t*m/2). Both are semistable cyclotomic rank-one modules.
    # Strict slope separation makes the free lane the proper first HN piece.
    t = 1
    while not (
        P**2 * 3 ** (m * t) > (9 * cap) ** (2 * m)
        and 3**t > 9 * cap
        and 3 ** (t * (m // 2)) > P
    ):
        t += 1
    return Place(m, t)


def rounded(r, spec):
    modulus, scale = spec
    return (2 * modulus * (r * scale % P) + P) // (2 * P)


def native_sum(word, offset, step):
    return sum(x * pow(OMEGA, offset + step * j, P) for j, x in enumerate(word)) % P


class Transfers:
    def __init__(self):
        self.work = Counter()
        self.tables = {}

    def table(self, m, grade, offset, stride, spec, place):
        """Support DP; store only grade, rounded scalar and optional absolute reading."""
        key = (m, grade, offset, stride, spec, place)
        if key in self.tables:
            return self.tables[key]
        modulus, _ = spec
        zero = place.zero if place else ()
        states = {(0, 0, zero)}
        for j in range(m):
            nxt = set()
            weight = rounded(pow(OMEGA, offset + stride * j, P), spec)
            for energy, residue, reading in states:
                bound = isqrt(grade - energy)
                for x in range(-bound, bound + 1):
                    label = place.step(reading, x, j) if place else ()
                    nxt.add((energy + x * x, (residue + x * weight) % modulus, label))
                    self.work["source DP transitions"] += 1
            states = nxt
            self.work["max single DP layer"] = max(
                self.work["max single DP layer"], len(states)
            )
        result = tuple(sorted((r, u) for e, r, u in states if e == grade))
        self.tables[key] = result
        self.work["source DP tables"] += 1
        self.work["finished grade-counter-reading records"] += len(result)
        return result

    def source(self, marked, plain, spec, target, radius):
        modulus, _ = spec
        available = {r for r, unused in plain}
        labels = set()
        for r, u in marked:
            for d in range(-radius, radius + 1):
                self.work["source counter probes"] += 1
                if (target + d - r) % modulus in available:
                    labels.add(u)
                    break
        return sorted(labels)


def final_fiber(a, d, energy, work):
    # f=a+X(c+Yd), Y=X^2. Fix three of four c coefficients, then solve
    # the exact original prime for the remaining coefficient and center it.
    target = (-(native_sum(a, 0, 2) + native_sum(d, 3, 4)) * pow(OMEGA, -1, P)) % P
    powers = [pow(OMEGA, 4 * j, P) for j in range(4)]
    results = []

    def visit(tail, left, residue):
        if len(tail) == 3:
            work["four-dimensional affine completions"] += 1
            c0 = (target - residue + P // 2) % P - P // 2
            if c0 * c0 == left:
                c = (c0,) + tail
                x = interleave(a, interleave(c, d))
                assert native_sum(x, 0, 1) == 0
                results.append(x)
            return
        bound = isqrt(left)
        j = 1 + len(tail)
        for v in range(-bound, bound + 1):
            work["four-dimensional prefix extensions"] += 1
            visit(tail + (v,), left - v * v, (residue + v * powers[j]) % P)

    assert 4 * energy < P * P
    visit((), energy, 0)
    return results


@cache
def shell(m, e):
    if not m:
        return ((),) if e == 0 else ()
    return tuple(
        (x,) + v
        for x in range(-isqrt(e), isqrt(e) + 1)
        for v in shell(m - 1, e - x * x)
    )


def main():
    assert pow(OMEGA, N, P) == P - 1
    transfers = Transfers()
    work = transfers.work
    history = {}
    for e in range(1, N + 1):
        first = certified_place(8, e)
        hits = {}
        report = Counter()
        first_named = set()
        first_winning = set()
        second_winning = set()
        for el in range(e + 1):
            er = e - el
            first_menu = transfers.source(
                transfers.table(8, el, 0, 2, ROOT_WINDOW, first),
                transfers.table(8, er, 1, 2, ROOT_WINDOW, None),
                ROOT_WINDOW,
                0,
                e // 2,
            )
            for r1 in first_menu:
                report["first readings"] += 1
                first_named.add(r1)
                a = first.decode(r1)
                if norm(a) != el:
                    report["first quotient empty"] += 1
                    continue
                # Native equations on b are retained in the affine child.
                # Its rounded RHS incurs one additional half unit of error.
                rhs = (-native_sum(a, 0, 2)) % P
                target = rounded(rhs, CHILD_WINDOW) % CHILD_WINDOW[0]
                second = certified_place(4, max(1, er))
                got_first = False
                for ed in range(er + 1):
                    ec = er - ed
                    second_menu = transfers.source(
                        transfers.table(4, ed, 3, 4, CHILD_WINDOW, second),
                        transfers.table(4, ec, 1, 4, CHILD_WINDOW, None),
                        CHILD_WINDOW,
                        target,
                        (er + 1) // 2,
                    )
                    for r2 in second_menu:
                        report["second readings"] += 1
                        d = second.decode(r2)
                        if norm(d) != ed:
                            report["second quotient empty"] += 1
                            continue
                        work["final affine fibers priced"] += 1
                        records = final_fiber(a, d, ec, work)
                        if not records:
                            report["empty final fibers"] += 1
                        for word in records:
                            assert norm(word) == e and word not in hits
                            hits[word] = (r1, r2, first.t, second.t)
                            first_winning.add(r1)
                            second_winning.add((r1, r2))
                            got_first = True
                if not got_first:
                    report["first affine fibers with no completion"] += 1
        history[e] = hits
        print(
            f"energy {e} root precision={first.t} distinct first labels={len(first_named)} "
            f"selection={dict(sorted(report.items()))} complete ranks={len(hits)}"
        )
        if hits:
            ranks = sorted(hits)
            inverse = {x: i for i, x in enumerate(ranks)}
            assert all(inverse[x] == i for i, x in enumerate(ranks))
            nonzero = [
                (x, hits[x]) for x in ranks if any(hits[x][0]) and any(hits[x][1])
            ]
            assert nonzero
            print(
                f"first occupied grade {e}; {len(first_winning)} winning first readings, "
                f"{len(second_winning)} winning reading pairs; "
                f"{len(nonzero)} words with two nonzero readings"
            )
            print(
                f"example word and local readings (a,d,first precision,second precision): {nonzero[0]}"
            )
            break
    audited = 0
    for e, hits in history.items():
        ref = set()
        for el in range(e + 1):
            for a, b in product(shell(8, el), shell(8, e - el)):
                audited += 1
                if (native_sum(a, 0, 2) + native_sum(b, 1, 2)) % P == 0:
                    ref.add(interleave(a, b))
        assert set(hits) == ref
    print("preparation charges", dict(sorted(work.items())))
    print("independent original physical pairs audited", audited)


if __name__ == "__main__":
    main()
