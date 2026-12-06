"""Check sibling Fourier contrasts exactly in an unramified quadratic ring."""

from itertools import product


def multiply(x, y, modulus):
    a, b = x
    c, d = y
    return ((a*c-b*d) % modulus, (a*d+b*c) % modulus)


def dot(x, y, modulus):
    a = multiply(x[0], y[0], modulus)
    b = multiply(x[1], y[1], modulus)
    return ((a[0]+b[0]) % modulus, (a[1]+b[1]) % modulus)


def check(modulus, generators):
    ring = list(product(range(modulus), repeat=2))
    units = {a for a in ring if any(c % 3 for c in a)}
    left, right = generators
    support = []
    for sign, v in ((1, left), (-1, right)):
        for a in units:
            support.append((tuple(multiply(a, x, modulus) for x in v), sign))

    # Tr(x) = 2 Re(x). Reduce the character sum by the cyclotomic polynomial.
    trace = {a: [2*multiply(a, y, modulus)[0] % modulus for y in ring]
             for a in ring}
    stride = modulus // 3
    for i, y0 in enumerate(ring):
        for j, y1 in enumerate(ring):
            counts = [0]*modulus
            for (a, b), sign in support:
                counts[(trace[a][i]+trace[b][j]) % modulus] += sign
            expected = 0
            if y0 in units or y1 in units:
                expected = int(dot(left, (y0, y1), modulus) == (0, 0))
                expected -= int(dot(right, (y0, y1), modulus) == (0, 0))
            counts[0] -= len(ring)*expected
            assert all(counts[k] == counts[k+stride] == counts[k+2*stride]
                       for k in range(stride))
    return len(ring)**2


if __name__ == "__main__":
    for modulus in (3, 9):
        step = modulus//3
        finite = (((0, 0), (1, 0)), ((step, 0), (1, 0)))
        reciprocal = (((1, 0), (0, 0)), ((1, 0), (0, step)))
        tested = sum(check(modulus, pair) for pair in (finite, reciprocal))
        print(f"base modulus {modulus}: {tested} exact Fourier coefficients")
