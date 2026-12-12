"""Independent bounded checks of the carry-prefix affine graph identity."""
from itertools import product
from math import isqrt


def mul(a, b):
    n = len(a)
    c = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[(i+j) % n] += x*y*(1 if i+j < n else -1)
    return tuple(c)


def member(x, y, h, q):
    return all((b-a) % q == 0 for a, b in zip(mul(h, x), y))


def main():
    cases = [(2, 2, 4, (1, 0), 2), (2, 4, 4, (1, 2), 2),
             (4, 2, 2, (1, 1, 1, 0), 1),
             (4, 4, 4, (1, 0, 1, 1), 1)]
    parent_checks = child_checks = branches = 0
    for n, s, m, krow, bound in cases:
        h = tuple(int(i == 0)+s*a for i, a in enumerate(krow))
        q = s*m
        for k in range(m.bit_length()):
            p = 1 << k
            residues = list(product(range(p), repeat=n))
            lookup = {tuple(v % p for v in mul(krow, x)): x for x in residues}
            assert len(lookup) == p**n  # independent finite unit test
            for word in product(range(-bound, bound+1), repeat=2*n):
                x, y = word[:n], word[n:]
                if not member(x, y, h, q):
                    continue
                assert all((b-a) % s == 0 for a, b in zip(x, y))
                carry = tuple((b-a)//s for a, b in zip(x, y))
                a = tuple(v % p for v in carry)
                x0 = lookup[a]
                y0 = mul(h, x0)
                delta = tuple(u-v for u, v in zip(word, x0+y0))
                assert all(v % p == 0 for v in delta)
                u, v = tuple(w//p for w in delta[:n]), tuple(w//p for w in delta[n:])
                assert member(u, v, h, q//p)
                parent_checks += 1
            child_words = [w for w in product(range(-1, 2), repeat=2*n)
                           if member(w[:n], w[n:], h, q//p)]
            for a, x0 in lookup.items():
                y0 = mul(h, x0)
                branches += 1
                for child in child_words:
                    w = tuple(v+p*u for v, u in zip(x0+y0, child))
                    assert member(w[:n], w[n:], h, q)
                    carry = tuple((v-u)//s for u, v in zip(w[:n], w[n:]))
                    assert all((v-u) % s == 0 for u, v in zip(w[:n], w[n:]))
                    assert tuple(v % p for v in carry) == a
                    assert any(w) or not any(a)
                    child_checks += 1
    for n, s in [(2, 4), (4, 4), (2, 8)]:
        mu = (s-1)**2+1
        # Scalar multiplication separates coefficients. A complete two-dimensional
        # box through mu suffices to certify each identical coordinate block.
        radius = isqrt(mu)
        costs = [x*x+y*y for x, y in product(range(-radius, radius+1), repeat=2)
                 if (x or y) and (y-(1+s)*x) % (s*s) == 0]
        assert min(costs) == mu
        assert mu > 2*n
        assert all(2*sum(a) < mu for a in product(range(2), repeat=n))
    print(f"parent memberships={parent_checks}; child memberships={child_checks}; "
          f"prefixes={branches}; separable controls=3; all exact checks passed")


if __name__ == "__main__":
    main()
