"""Reconstruct paired-band words directly from measured sibling lag tables."""

import argparse
from functools import cache
from math import isqrt

from gaussian_band_norm import native_value
from norm_lag_tree import tables_for
from sympy.polys.domains import ZZ_I


def conj(z):
    return ZZ_I(z.x, -z.y)


def norm(z):
    return int(z.x * z.x + z.y * z.y)


@cache
def disk(e):
    r = isqrt(e)
    return tuple(
        ZZ_I(x, y)
        for x in range(-r, r + 1)
        for y in range(-r, r + 1)
        if x * x + y * y <= e
    )


def physical(digits, n):
    full = list(digits) + [ZZ_I.zero] * (n // 2 - len(digits))
    return tuple(int(z.x) for z in full) + tuple(int(z.y) for z in full)


def read_chart(n, p, omega, e, w, cats):
    m = n // 2
    assert 1 <= w <= m // 2
    slots = {
        j: {ZZ_I(x, -y) for x, y, _ in cats[2 * j]}
        for j in range(1, min(w, m // 2 - 1) + 1)
    }
    middle = {v[0] for v in cats[m]}
    steps = range(1, (w + 1) // 2)
    answers = set()
    charged = []

    def decode_endpoints(a, b):
        E = e - norm(a) - norm(b)
        choices = []
        gaps = []
        for t in steps:
            values = slots[w - t]
            differences = {h - v for h in values for v in values}
            gap = 4 * E + 1
            row = []
            for x in disk(4 * E):
                for y in disk(4 * E - norm(x)):
                    cost = norm(x) + norm(y)
                    key = b * conj(x) + conj(a) * y
                    if cost and key in differences:
                        gap = min(gap, cost)
                    if cost <= E:
                        row.append((cost, x, y, key))
            gaps.append(gap)
            choices.append(sorted(row, key=lambda pair: pair[0]))
        remaining = 4 * E
        cap = 0
        for gap in sorted(gaps):
            if remaining < gap:
                break
            remaining -= gap
            cap += 1
        charged.append(cap)
        digits = [ZZ_I.zero] * (w + 1)
        digits[0], digits[w] = a, b

        def fill(t, budget, errors):
            if t not in steps:

                def check():
                    word = physical(digits, n)
                    if not native_value(word, omega, p):
                        assert sum(y * y for y in word) == e
                        answers.add(word)

                if w % 2:
                    if not budget:
                        check()
                else:
                    for z in disk(budget):
                        if norm(z) == budget:
                            digits[w // 2] = z
                            check()
                return
            j = w - t
            shift = sum(
                (digits[j + i] * conj(digits[i]) for i in range(1, t)), ZZ_I.zero
            )
            seen = False
            for cost, x, y, key in choices[t - 1]:
                if cost > budget:
                    break
                if key + shift not in slots[j]:
                    continue
                if seen and errors == cap:
                    break
                digits[t], digits[j] = x, y
                fill(t + 1, budget - cost, errors + int(seen))
                seen = True

        fill(1, E, 0)

    for a in disk(e):
        if not a:
            continue
        for b in disk(e - norm(a)):
            if not b:
                continue
            leading = b * conj(a)
            if w == m // 2:
                if leading.x - leading.y not in middle:
                    continue
            elif leading not in slots[w]:
                continue
            decode_endpoints(a, b)
    return answers, charged


def direct(n, p, omega, e, w):
    answers = set()

    def visit(digits, budget):
        if len(digits) == w + 1:
            if budget or not digits[0] or not digits[-1]:
                return
            word = physical(digits, n)
            if not native_value(word, omega, p):
                answers.add(word)
            return
        for z in disk(budget):
            visit(digits + [z], budget - norm(z))

    visit([], e)
    return answers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--degree32", action="store_true", help="include the longer eight-width check"
    )
    args = parser.parse_args()
    cases = [(8, 337, 191, 6, 11, 2), (16, 1153, 194, 4, 97, 2)]
    if args.degree32:
        cases.append((32, 5953, 2840, 4, 11, 1))
    for n, p, omega, e, M, k in cases:
        cats = tables_for(n, p, omega, e, M, k)
        total = 0
        for w in range(1, n // 4 + 1):
            words, caps = read_chart(n, p, omega, e, w, cats)
            assert words == direct(n, p, omega, e, w)
            print(
                f"n={n} width={w} actual words={len(words)} maximum computed exceptions={max(caps, default=0)}"
            )
            total += len(words)
        assert total


if __name__ == "__main__":
    main()
