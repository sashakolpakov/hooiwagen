"""Native binary mask certificates from an auxiliary rotation pin and rounded prime rows."""

from collections import defaultdict
from math import isqrt


def prime(a):
    return a >= 2 and all(a % j for j in range(2, isqrt(a) + 1))


def next_prime(a):
    while not prime(a):
        a += 1
    return a


def add(basis, word):
    while word:
        pivot = word.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = word
            return
        word ^= basis[pivot]


def intersection(left, right):
    """Intersect two binary vector spaces. The carried word lifts its quotient image."""
    reducers = sorted(right, reverse=True)
    image = {}
    result = {}
    for original in left.values():
        value = original
        for pivot in reducers:
            if (value >> pivot) & 1:
                value ^= right[pivot]
        lift = original
        while value:
            pivot = value.bit_length() - 1
            if pivot not in image:
                image[pivot] = value, lift
                break
            other, second = image[pivot]
            value ^= other
            lift ^= second
        if not value:
            add(result, lift)
    return result


def affine_dimension(basis, flag):
    return len(basis) - 1 if any(v & flag for v in basis.values()) else -1


def affine_words(basis, flag):
    if not any(v & flag for v in basis.values()):
        return
    pivot = max(basis)
    assert 1 << pivot == flag
    points = [basis[pivot] ^ flag]
    for key, row in basis.items():
        if key != pivot:
            points.extend([point ^ row for point in points])
    yield from points


def literal(a, i, n):
    if a == 0:
        return 0
    return 1 << (i + n * (2 * (abs(a) - 1) + (a < 0)))


def decode(code, n, bound):
    values = []
    for i in range(n):
        digits = [v for v in range(-isqrt(bound), isqrt(bound) + 1) if literal(v, i, n) & code]
        if len(digits) > 1:
            return None
        values.append(digits[0] if digits else 0)
    return tuple(values)


def row_weights(n, p, omega, modulus, scale):
    raw = [(scale * pow(omega, i, p)) % p for i in range(n)]
    rounded = [(modulus * a + p // 2) // p for a in raw]
    squared_error = sum((p * z - modulus * a) ** 2 for z, a in zip(rounded, raw))
    return modulus, rounded, squared_error


def chart_hulls(n, p, ell, rho, specs, cap, reps, flag):
    """Propagate spans of augmented physical bit encodings jointly with all paid residues."""
    states = {(0, (0,) * (len(specs) + 1)): {flag.bit_length() - 1: flag}}
    moduli = [ell] + [row[0] for row in specs]
    cost = 0
    peak = 1
    for i in range(n):
        following = defaultdict(dict)
        weights = [pow(rho, i, ell)] + [row[1][i] for row in specs]
        for (energy, residues), basis in states.items():
            room = isqrt(cap - energy)
            for digit in range(-room, room + 1):
                next_residues = tuple(
                    (r + digit * w) % m for r, w, m in zip(residues, weights, moduli)
                )
                dest = following[energy + digit * digit, next_residues]
                mark = literal(digit, i, n)
                for vector in basis.values():
                    add(dest, vector ^ mark if vector & flag else vector)
                    cost += 1
        states = following
        peak = max(peak, len(states))
    hulls = defaultdict(dict)
    for (e, residues), basis in states.items():
        c, *remaining = residues
        if not e or c not in reps:
            continue
        if all(
            (p * min(s, (-s) % q)) ** 2 <= e * squared_error
            for s, (q, _, squared_error) in zip(remaining, specs)
        ):
            for vector in basis.values():
                add(hulls[e, c], vector)
    return hulls, peak, cost


def rotations(x):
    for _ in range(2 * len(x)):
        yield x
        x = (-x[-1],) + x[:-1]


def direct_words(n, e):
    if not n:
        if not e:
            yield ()
        return
    for v in range(-isqrt(e), isqrt(e) + 1):
        for tail in direct_words(n - 1, e - v * v):
            yield (v,) + tail


def replay():
    n, p, omega = 8, 881, 767
    cap = n
    rank_cap = 8
    ell = 1 + 2 * n * ((n * n + 2 * n - 2) // (2 * n))
    while ell == p or not prime(ell):
        ell += 2 * n
    rho = next(a for a in range(2, ell) if pow(a, n, ell) == ell - 1)
    reps = {min(t * pow(rho, j, ell) % ell for j in range(2 * n)) for t in range(ell)}
    q1, q2 = next_prime(2 * n), 4 * n - 1
    while not prime(q2):
        q2 -= 1
    flag = 1 << (2 * n * isqrt(cap))
    specs = [(q1, 1)]
    hulls = None
    peak = operations = 0
    for g in range(1, n + 1):
        rows = [row_weights(n, p, omega, q, s) for q, s in specs + [(q2, g)]]
        candidate, used, work = chart_hulls(n, p, ell, rho, rows, cap, reps, flag)
        peak, operations = max(peak, used), operations + work
        if hulls is None:
            hulls = dict(candidate)
        else:
            hulls = {ec: intersection(basis, candidate[ec]) for ec, basis in hulls.items()}

    native = [pow(omega, i, p) for i in range(n)]
    aux = [pow(rho, i, ell) for i in range(n)]
    winning = None
    verified = set()
    charged = 0
    for energy in range(1, cap + 1):
        for c in sorted(reps):
            basis = hulls.get((energy, c), {})
            dim = affine_dimension(basis, flag)
            if dim > rank_cap:
                raise RuntimeError(f"unpriced affine dimension {dim} at {(energy, c)}")
            for code in affine_words(basis, flag):
                charged += 1
                word = decode(code, n, cap)
                if word is None or sum(v * v for v in word) != energy:
                    continue
                if sum(v * w for v, w in zip(word, aux)) % ell != c:
                    continue
                if sum(v * w for v, w in zip(word, native)) % p == 0:
                    winning = energy, c
                    verified.update(rotations(word))
        if winning:
            break
    assert winning
    mu, c = winning
    reference = set()
    for energy in range(1, mu + 1):
        for word in direct_words(n, energy):
            if sum(a * b for a, b in zip(word, native)) % p == 0:
                assert energy == mu
                reference.add(word)
    assert reference == verified

    controls = [
        ("auxiliary pin alone", []),
        ("pin and one rounded row", [(next_prime(ell + 1), 1)]),
        ("pin and two rounded rows", specs + [(q2, 5)]),
    ]
    ground_hull = {}
    for word in verified:
        code = sum(literal(v, i, n) for i, v in enumerate(word))
        add(ground_hull, code | flag)
    print(f"auxiliary prime {ell}, root {rho}, representatives {sorted(reps)}")
    print(f"tested all {n} two-row systems, peak occupied DP states {peak}, span insertions {operations}")
    print(f"through winning grade {mu}: {charged} affine candidates, {len(verified)} native minima")
    print(f"unpinned true signed-bit affine dimension {affine_dimension(ground_hull, flag)}")
    dimensions = []
    for description, spec in controls:
        rows = [row_weights(n, p, omega, q, s) for q, s in spec]
        control, _, _ = chart_hulls(n, p, ell, rho, rows, mu, reps, flag)
        dim = affine_dimension(control[mu, c], flag)
        dimensions.append(dim)
        print(f"{description} at c={c}: affine dimension {dim}, binary rejection density 1/{2**(dim + 1)}")
    assert (mu, c, len(verified)) == (7, 19, 16) and dimensions == [31, 1, 0]


if __name__ == "__main__":
    replay()
