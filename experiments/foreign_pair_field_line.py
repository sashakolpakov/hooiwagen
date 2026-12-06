"""Price Gaussian lines from five foreign probes, then audit their covered slopes.

The five-target design was chosen on this previously studied fixture. Both
searches run without the shell or its slopes. The elementary set is written
directly. The second set recomputes minimum-energy foreign lifts from the input.
"""

from itertools import combinations
from math import gcd, isqrt

from flint import fmpz_mat

N, P, ROOT = 8, 881, 767
I = pow(ROOT, 4, P)
POWERS = tuple(pow(ROOT, j, P) for j in range(N))
PROBE_CAP, CAP = 5, 7


def ball(cap, prefix=(), used=0):
    if len(prefix) == N:
        yield used, prefix
        return
    radius = isqrt(cap - used)
    for digit in range(-radius, radius + 1):
        yield from ball(cap, prefix + (digit,), used + digit * digit)


def residue(word):
    return sum(a * b for a, b in zip(word, POWERS)) % P


def project(word):
    # Two fixed Gaussian slots of R, in the order (Re x, Im x, Re y, Im y).
    return word[0], word[4], word[1], word[5]


def physical_pair(x_re, x_im, y_re, y_im):
    return x_re, y_re, 0, 0, x_im, y_im, 0, 0


def probes():
    elementary = [
        physical_pair(a, b, 2, 0) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1))
    ] + [physical_pair(0, 0, 1, 0)]
    targets = [residue(word) for word in elementary]
    assert targets == [(2 * ROOT + unit) % P for unit in (1, -1, I, -I)] + [ROOT]
    assert len(set(targets)) == 5 and 0 not in targets
    best = {}
    tested = 0
    for used, word in ball(PROBE_CAP):
        tested += 1
        tag = residue(word)
        if tag in targets and (tag not in best or (used, word) < best[tag]):
            best[tag] = used, word
    nearest = [best[tag][1] for tag in targets]
    print(
        f"Five foreign targets {targets}; {tested} physical words through {PROBE_CAP}; "
        f"nearest energies {[best[tag][0] for tag in targets]}"
    )
    return {"elementary representatives": elementary, "nearest physical lifts": nearest}


def line(pair):
    a, b, c, d = pair
    assert any(pair)
    if c == d == 0:
        return 1, 0, 0
    num_re, num_im, denom = a * c + b * d, b * c - a * d, c * c + d * d
    content = gcd(num_re, num_im, denom)
    return num_re // content, num_im // content, denom // content


def native_fiber(slope):
    """Saturated integral kernel of two line equations and the original prime row."""
    u, v, den = slope
    real = physical_pair(den, 0, -u, v)
    imag = physical_pair(0, den, -v, -u)
    # The ninth, unrestricted integer is the quotient in eval(f)=p*k.
    constraints = [*zip(real, imag, POWERS), (0, 0, -P)]
    echelon, transform = fmpz_mat(constraints).hnf(transform=True)
    kernel = [
        row[:N]
        for row, image in zip(transform.tolist(), echelon.tolist())
        if not any(image)
    ]
    basis = fmpz_mat(kernel).hnf().tolist()
    assert len(basis) == N - 2
    return {
        next(j for j, value in enumerate(row) if value): tuple(map(int, row))
        for row in basis
    }


def price_line(slope):
    basis = native_fiber(slope)
    found = set()
    nodes = 0

    def visit(site, partial, remaining):
        nonlocal nodes
        nodes += 1
        if site == N:
            if any(partial):
                assert residue(partial) == 0
                assert not any(project(partial)) or line(project(partial)) == slope
                found.add(partial)
            return
        row = basis.get(site)
        if row is None:
            cost = partial[site] ** 2
            if cost <= remaining:
                visit(site + 1, partial, remaining - cost)
            return
        radius = isqrt(remaining)
        offset, pivot = partial[site], row[site]
        assert pivot > 0
        lo = -((radius + offset) // pivot)
        hi = (radius - offset) // pivot
        for coeff in range(lo, hi + 1):
            new = tuple(x + coeff * y for x, y in zip(partial, row))
            visit(site + 1, new, remaining - new[site] ** 2)

    visit(0, (0,) * N, CAP)
    return found, nodes


def solve(cloud):
    pairs = [project(word) for word in cloud]
    assert len(set(pairs)) == len(pairs) == 5
    assert len({residue(word) for word in cloud}) == len(cloud)
    differences = [
        tuple(a - b for a, b in zip(left, right))
        for left, right in combinations(pairs, 2)
    ]
    result = []
    for kind, vectors in (("individual", pairs), ("pair difference", differences)):
        slopes = {line(pair) for pair in vectors}
        words = set()
        nodes = 0
        for slope in slopes:
            found, visited = price_line(slope)
            words.update(found)
            nodes += visited
        print(
            f"  {kind}: {len(vectors)} probes, {len(slopes)} lines, "
            f"{nodes} HNF nodes, {len(words)} native words"
        )
        result.append(words)
    return result


def audit(cloud, found, original):
    pairs = [project(word) for word in cloud]
    recovered = set()
    for word in original:
        a, b, c, d = project(word)
        y = (c + I * d) % P
        assert y
        slope = (a + I * b) * pow(y, -1, P) % P
        readings = {(a + I * b - slope * (c + I * d)) % P for a, b, c, d in pairs}
        for first, second in combinations(pairs, 2):
            x_re, x_im, y_re, y_im = (v - w for v, w in zip(first, second))
            det_re = x_re * c - x_im * d - y_re * a + y_im * b
            det_im = x_re * d + x_im * c - y_re * b - y_im * a
            assert det_re * det_re + det_im * det_im <= 4 * PROBE_CAP * CAP < P
            if (det_re + I * det_im) % P == 0:
                assert det_re == det_im == 0
        if len(readings) < len(pairs):
            assert len(readings) == 4
            recovered.add(word)
    assert found == recovered


def main():
    assert pow(ROOT, N, P) == -1 % P and P > (2 * CAP) ** 2
    clouds = probes()
    results = {}
    for name, cloud in clouds.items():
        print(name)
        results[name] = solve(cloud)
    # The original shell and its actual finite-field slopes enter only in this audit.
    tested = 0
    original = set()
    for used, word in ball(CAP):
        tested += 1
        if used and residue(word) == 0:
            assert used == CAP
            original.add(word)
    assert tested == 12369 and len(original) == 16
    for name, expected in (
        ("elementary representatives", 8),
        ("nearest physical lifts", 4),
    ):
        direct, recovered = results[name]
        assert not direct and len(recovered) == expected
        audit(clouds[name], recovered, original)
    print(
        f"Original reference: {tested} physical words, 16 minima at seven; "
        "every recovered word has four residual values on its five probes."
    )


if __name__ == "__main__":
    main()
