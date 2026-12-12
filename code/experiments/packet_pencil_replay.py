"""Degree-eight split-prime packet interpolation. Requires python-flint.

The search input is an integer pencil and an integer pair height. Split prime
powers are recovered from the fifth invariant of a multiplication matrix.
The coefficients below were engineered by CRT. The interpolation routine does
not have access to the engineering recipe, an integer slope, or a target word.
All local rational slope classes at those split prime powers are catalogued.
The engineered fixture does not guarantee coverage on other input pencils.
"""

from math import comb, gcd
from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

N = 8
A = (1, 1, 0, 0, 0, 0, 0, 0)
B = (
    -62921917472,
    10484389139,
    8458602965,
    -8045841854,
    44544689237,
    79665640,
    -44506199182,
    -32126037771,
)
HEIGHT = 10
DEGREE = 2


def ev(a, t, m):
    return sum(v * pow(t, i, m) for i, v in enumerate(a)) % m


def conjugate(a, e):
    out = [0] * N
    for i, v in enumerate(a):
        j = i * e % (2 * N)
        out[j % N] += v if j < N else -v
    return fmpz_poly(out)


def primitive_ratio(a, b):
    cycl = fmpz_poly([0, 1]) ** N + 1
    av, bv = fmpz_poly(list(a)), fmpz_poly(list(b))
    return all(
        (av * conjugate(b, e) - bv * conjugate(a, e)) % cycl != 0
        for e in range(3, 2 * N, 2)
    )


def hensel_root(r, p, mod):
    assert (r**N + 1) % mod == 0
    digit = (-(r**N + 1) // mod) * pow(N * r ** (N - 1), -1, p) % p
    return r + mod * digit


def kernel_add(H, row, mod):
    """Rows of H form a full lattice; intersect it with row dot v == 0 mod."""
    d = H.nrows()
    residues = [sum(int(H[i, j]) * row[j] for j in range(d)) % mod for i in range(d)]
    old_det = abs(int(H.det()))
    # First-coordinate-zero rows encode the full preimage, with quotients.
    matrix = fmpz_mat(
        [[v] + [int(i == j) for j in range(d)] for i, v in enumerate(residues)]
        + [[mod] + [0] * d]
    )
    tri = matrix.hnf()
    assert tri[0, 0] == gcd(mod, *residues) and all(
        tri[i, 0] == 0 for i in range(1, d + 1)
    )
    kernel = fmpz_mat(
        [[int(tri[i, j]) for j in range(1, d + 1)] for i in range(1, d + 1)]
    )
    new = (kernel * H).hnf()
    assert abs(int(new.det())) == old_det * mod // gcd(mod, *residues)
    return new


def identity(n):
    return fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])


def acquire_prime_depths(a, b, minimum_places):
    # At a fully split odd p, evaluations diagonalize multiplication over Z_p:
    # the sorted p-valuations on the Smith diagonal are the sorted local ones.
    X = fmpz_poly([0, 1])
    cycl = X**N + 1
    delta = (
        fmpz_poly(list(a)) * conjugate(b, 2 * N - 1)
        - fmpz_poly(list(b)) * conjugate(a, 2 * N - 1)
    ) % cycl
    assert delta != 0
    rows = []
    for i in range(N):
        r = (X**i * delta) % cycl
        rows.append([int(r[j]) for j in range(N)])
    smith = fmpz_mat(rows).snf()
    cutoff = smith[N - minimum_places, N - minimum_places]
    factors = [(int(p), h) for p, h in cutoff.factor() if p % (2 * N) == 1]
    print(
        "minimum_conjugacy_places",
        minimum_places,
        "Smith_cutoff",
        cutoff,
        "acquired_split_depths",
        factors,
    )
    return factors


def catalogue(a, b, prime_depths):
    groups = {}
    for p, H in prime_depths:
        assert fmpz(p).is_prime() and p % (2 * N) == 1
        Z = fmpz_mod_poly_ctx(p)
        roots = sorted(int(v) for v, e in (Z.gen() ** N + 1).roots() if e == 1)
        assert len(roots) == N
        weights = {}
        for h in range(1, H + 1):
            mod = p**h
            bins = {}
            for r in roots:
                # a is a unit at every split root: no projective infinity nodes.
                assert gcd(ev(a, r, mod), p) == 1
                v = -ev(b, r, mod) * pow(ev(a, r, mod), -1, mod) % mod
                bins.setdefault(v, []).append(r)
            new_weights = {}
            for v, rs in sorted(bins.items()):
                W = len(rs) + (weights.get(v % (mod // p), 0) if h > 1 else 0)
                groups[p, h, v] = (tuple(sorted(rs)), W)
                new_weights[v] = W
            weights = new_weights
            if h < H:
                roots = [hensel_root(r, p, mod) for r in roots]
    return groups


def fit(groups, k):
    H = identity(k + 1)
    rows = 0
    for (p, h, v), (_, W) in groups.items():
        for j in range(k + 1):
            exponent = W - h * j
            if exponent <= 0:
                continue
            mod = p**exponent
            row = [
                (comb(i, j) * pow(v, i - j, mod)) % mod if i >= j else 0
                for i in range(k + 1)
            ]
            H = kernel_add(H, row, mod)
            rows += 1
    red = H.lll(gram="exact")
    coeff = tuple(int(red[0, j]) for j in range(k + 1))
    for (p, h, v), (_, W) in groups.items():
        for j in range(k + 1):
            val = sum(comb(i, j) * coeff[i] * v ** (i - j) for i in range(j, k + 1))
            assert val % p ** max(0, W - h * j) == 0
    return coeff, abs(int(H.det())), rows


def recover(a, b, factors, height, k):
    groups = catalogue(a, b, factors)
    coeff, index, rows = fit(groups, k)
    # Goal class: for each supplied p, at its terminal depth the word
    # vanishes on >=2 distinct roots. Compute its least guaranteed dividend.
    D = 1
    for p, h in factors:
        qualifying = [
            W
            for (pp, hh, v), (rs, W) in groups.items()
            if (pp, hh) == (p, h) and len(rs) >= 2
        ]
        assert qualifying
        D *= p ** min(qualifying)
    arch = sum(abs(q) for q in coeff) * height**k
    print(
        "bounded_primitive_pair_height",
        height,
        "degree",
        k,
        "local_Hasse_congruences",
        rows,
    )
    print(
        "packet_summary",
        [
            (
                p,
                h,
                sorted(
                    (len(rr), W)
                    for (pp, hh, _), (rr, W) in groups.items()
                    if (pp, hh) == (p, h)
                ),
            )
            for p, H in factors
            for h in range(1, H + 1)
        ],
    )
    print("HNF_determinant", index, "integer_vanishing_polynomial", coeff)
    print(
        "uniform_bound_abs_Q",
        arch,
        "certified_divisor_on_goal_class",
        D,
        "strict",
        arch < D,
    )
    if arch >= D:
        print("INCONCLUSIVE")
        return []
    # Q(x,y)=0 over Z now holds universally on the goal class by homogeneous
    # Hasse expansion, entirely before integer factorization or slope testing.
    P = fmpz_poly(list(coeff))
    c, fac = P.factor()
    print("content", c, "primitive_factors", [(str(q), int(e)) for q, e in fac])
    slopes = set()
    for q, _ in fac:
        if q.degree() == 1:
            x, y = -int(q[0]), int(q[1])
            if y < 0:
                x, y = -x, -y
            if max(abs(x), y) <= height:
                slopes.add((x, y))
    # y=0 cannot meet the goal: a is a unit at every catalogue place.
    hits = []
    for x, y in sorted(slopes):
        if any(y % p == 0 for p, _ in factors):
            continue
        packet = []
        for p, h in factors:
            v = x * pow(y, -1, p**h) % p**h
            rs, W = groups.get((p, h, v), ((), 0))
            if len(rs) < 2:
                break
            packet.append((p, h, rs, W))
        else:
            g = tuple(x * i + y * j for i, j in zip(a, b))
            assert (
                gcd(x, y) == 1
                and sum(q * x**j * y ** (k - j) for j, q in enumerate(coeff)) == 0
            )
            hits.append(((x, y), g, packet))
    return hits


def verify(a, b, hits):
    """Independent residue-kernel HNF and direct resultant; no interpolant."""
    cycl = fmpz_poly([0, 1]) ** N + 1
    for (x, y), g, packet in hits:
        H = identity(N)
        target_index = 1
        for p, h, rs, _ in packet:
            assert len({r % p for r in rs}) == len(rs)
            for r in rs:
                assert ev(g, r, p**h) == 0
                H = kernel_add(H, [pow(r, i, p**h) for i in range(N)], p**h)
                target_index *= p**h
        assert abs(H.det()) == target_index
        norm = abs(int(cycl.resultant(fmpz_poly(list(g)))))
        assert norm % target_index == 0
        actual = []
        for p, _, _, _ in packet:
            v, tmp = 0, norm
            while tmp % p == 0:
                v += 1
                tmp //= p
            actual.append((p, v))
        print("recovered_slope", (x, y), "matching_root_lifts", packet)
        print(
            "word",
            g,
            "word_ideal_HNF_index",
            target_index,
            "actual_norm",
            norm,
            "actual_valuations",
            actual,
        )


if __name__ == "__main__":
    assert primitive_ratio(A, B)  # Trivial stabilizer implies degree 8 and nonreality.
    factors = acquire_prime_depths(A, B, N // 2)
    result = recover(A, B, factors, HEIGHT, DEGREE)
    verify(A, B, result)
    assert [pair for pair, _, _ in result] == [(5, 3)]  # postselection regression only
