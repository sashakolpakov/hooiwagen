"""Native quadratic acquisition, mixed coset targets, and all binomial controls."""

from math import gcd, isqrt

from flint import fmpz, fmpz_mat
from rational_binomial_targets import evaluate, slope


def energy(v):
    return sum(x * x for x in v)


def quadratic_norm(n, g):
    c, b, lead = g
    assert lead == 1
    r, s = 1, 0
    for _ in range(n):
        r, s = -c * s, r - b * s
    r += 1
    return r * r - b * r * s + c * s * s


def discover(n, p, omega):
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    rows = fmpz_mat([[p, 0, 0], [-omega, 1, 0], [-pow(omega, 2, p), 0, 1]])
    reduced = rows.lll(delta=0.99, eta=0.51, gram="exact")
    g = [int(x) for x in reduced.tolist()[0]]
    content = gcd(*g) * (1 if g[-1] > 0 else -1)
    g = [x // content for x in g]
    assert g[-1] == 1 and evaluate(g, omega, p) == 0
    assert 4 * energy(g) ** 2 < p
    size = quadratic_norm(n, g)
    assert size % p == 0
    return g, size // p


def convolution(g, numerator, den):
    n = len(numerator)
    out = []
    for i in range(n):
        value = sum(
            c * numerator[(i - j) % n] * (-1 if i < j else 1) for j, c in enumerate(g)
        )
        digit, rem = divmod(value, den)
        assert rem == 0
        out.append(digit)
    return tuple(out)


def check_tower(labels, omega, p, target=0):
    """Verify that every prescribed child is recovered in the original coordinates."""
    if len(labels) == 1:
        assert labels[0] == (target + p // 2) % p - p // 2
        return
    even, odd = labels[::2], labels[1::2]
    eta = omega * omega % p
    right = evaluate(odd, eta, p)
    left = (target - omega * right) % p
    assert evaluate(even, eta, p) == left
    check_tower(even, eta, p, left)
    check_tower(odd, eta, p, right)


def foreign_case(p, omega):
    n = 8
    g, index = discover(n, p, omega)
    a = g[0]
    assert g == [a, 1, 1] and index == 17 and a % 34 == 5
    roots = [r for r in range(17) if evaluate(g, r, 17) == 0 and pow(r, n, 17) == 16]
    assert roots == [3]
    assert (a - 2) ** 2 * 221 > (a + 2) ** 2 * 204
    winners = set()
    for j in range(1, 17):
        v = tuple((j * pow(roots[0], -i, 17) + 8) % 17 - 8 for i in range(n))
        assert energy(v) == 204
        f = convolution(g, v, 17)
        assert evaluate(f, omega, p) == 0 and all(f)
        check_tower(f, omega, p)
        winners.add(f)
    costs = {energy(f) for f in winners}
    assert len(costs) == 1 and len(winners) == 16
    q = costs.pop()
    assert q < energy(g)
    # Check the exact planar optimum at each primitive reordering, independently
    # of the resultant lower bound, and compare using conservative integers.
    bin_h = min(slope(n, p, pow(omega, j, p))[2] for j in range(1, 2 * n, 2))
    denominator = (2 + isqrt(a**3)) ** 8
    assert bin_h * denominator >= p**3
    print(
        f"n=8 prime bits={p.bit_length()}, acquired {g}, index={index}, "
        f"minimum={q}, filter={energy(g)}, shell={len(winners)}, "
        f"best reordered binomial index bits={bin_h.bit_length()}"
    )


def dyadic_case(n, p, omega):
    g, index = discover(n, p, omega)
    a = g[0] - 1
    assert g == [a + 1, -a, 1] and index == 2 and a >= 8 * n and a % 2
    assert 2 * (a - (n - 2)) ** 2 > a * a + n - 2
    f = convolution(g, (1,) * n, 2)
    assert f == (a, 0) + (1,) * (n - 2) and energy(f) == a * a + n - 2
    check_tower(f, omega, p)
    print(
        f"n={n} prime bits={p.bit_length()}, acquired {g}, index=2, "
        f"minimum={energy(f)}, filter={energy(g)}"
    )


if __name__ == "__main__":
    foreign_case(4873998759031938338571132577, 2086826871081052683759401151)
    foreign_case(
        26606663030447220276602585938660828054814091449379521477715388847009204897,
        22805711147715289053044283456177533145982321761767465577732475125215410384,
    )
    dyadic_case(
        16,
        6400869832050260198003661880828348658714664305608067672993,
        1813233232278961330425587102418151965201907521822018628723,
    )
    dyadic_case(
        32,
        21745065551705196019911865831209814829580221545310422448541107065996935154132809180369790620123713,
        14343956435708027809638173478850265531353592733710229107878613931866261918900855205419994181352650,
    )
