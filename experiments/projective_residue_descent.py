#!/usr/bin/env python3
"""Exact finite replay of a supplied projective-residue descent.

Run: python3 experiments/projective_residue_descent.py
Requires python-flint.  Predictor lists are PLANTED from a known minimum,
then corrupted and mixed with a distractor.  They are not an input-only
predictor construction.  FLINT LLL followed by an exact energy check is an
explicit fixture substitute for Theorem B(b), not its implementation.
NOPE branches are checked against the proved complete fixture shell;
failure of LLL alone is never used as a nonexistence certificate.

The input is (2-zeta) R^t in coefficient metric.  Its complete minimum
shell consists of the signed scalar rotations of its t displayed generators:
q((2-zeta)u)=q(u)+2q((1-zeta)u)>=5 for nonzero integral u.
Equality forces q(u)=1.  Independent brute force checks small cases too.
"""

from dataclasses import dataclass
from itertools import combinations, product
from math import gcd
from time import perf_counter

from flint import fmpq_mat, fmpz_mat


# A Proth certificate proves primality; no large-prime table or factorization.
P = 553 * 2**256 + 1
CAP = 5


def col(v):
    return fmpz_mat([[int(x)] for x in v])


def identity(n):
    return fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])


def vec(v):
    return tuple(int(v[i, 0]) for i in range(v.nrows()))


def columns(vectors):
    return fmpz_mat([list(row) for row in zip(*vectors)])


def energy(v):
    return sum(x*x for x in v)


def rotate(v, n, t, steps=1):
    v = list(v)
    for _ in range(steps):
        v = sum(([-v[c*n+n-1]] + v[c*n:c*n+n-1] for c in range(t)), [])
    return tuple(v)


def evaluate(v, root):
    result = 0
    for x in reversed(v):
        result = (result * root + x) % P
    return result


def hnf(basis):
    return basis.transpose().hnf().transpose()


def native_member(v, n, t):
    modulus = 2**n + 1
    return all(sum(v[c*n+i] * 2**i for i in range(n)) % modulus == 0
               for c in range(t))


def principal_basis(n, t):
    basis, shell = [], []
    for c in range(t):
        v = tuple(2 if i == c*n else -1 if i == c*n+1 else 0
                  for i in range(n*t))
        for _ in range(n):
            basis.append(v)
            shell.extend((v, tuple(-x for x in v)))
            v = rotate(v, n, t)
    return columns(basis), tuple(shell)


def kernel_mod_row(basis, row):
    """Actual integral HNF of basis Z^d intersect ker(row mod P)."""
    d = basis.ncols()
    a = [sum(row[i] * int(basis[i, j]) for i in range(basis.nrows())) % P
         for j in range(d)]
    pivot = next(i for i, x in enumerate(a) if x)
    inverse = pow(a[pivot], -1, P)
    k = fmpz_mat(d, d)
    for j in range(d):
        if j == pivot:
            k[j, j] = P
        else:
            k[j, j] = 1
            k[pivot, j] = -(a[j] * inverse % P)
    return hnf(basis * k)


def integer_kernel(matrix):
    """Saturated Z-kernel, using a unimodular row-HNF transformation."""
    h, u = matrix.transpose().hnf(transform=True)
    zero_rows = [i for i in range(h.nrows())
                 if all(h[i, j] == 0 for j in range(h.ncols()))]
    return fmpz_mat([[int(u[i, j]) for j in range(u.ncols())]
                     for i in zero_rows]).transpose()


def saturate_line(basis, embedding):
    """basis Z^d intersect span_Q(embedding), not just its displayed span_Z."""
    null, dimension = embedding.transpose().nullspace()
    annihilator = fmpz_mat([[int(null[i, j]) for i in range(null.nrows())]
                            for j in range(dimension)])
    result = basis * integer_kernel(annihilator * basis)
    assert result.ncols() == embedding.ncols()
    assert (annihilator * result).is_zero()
    return hnf(result)


def pullbacks(embedding, vectors):
    left = fmpq_mat(embedding.transpose() * embedding).inv() * fmpq_mat(embedding.transpose())
    result = []
    for v in vectors:
        q = left * fmpq_mat(col(v))
        if all(q[i, 0].denominator == 1 for i in range(q.nrows())):
            z = tuple(int(q[i, 0]) for i in range(q.nrows()))
            if embedding * col(z) == col(v):
                result.append(z)
    return tuple(result)


@dataclass
class Seed:
    name: str
    samples: tuple                 # one t-vector at each split root
    scale: int | None = None       # validation only; never chooses a candidate
    target: tuple | None = None    # likewise: checks the planted witness itself


def local_data(seed, j, n, t, omega):
    m, inverse2 = n//2, (P+1)//2
    rho = pow(omega, 2*j+1, P)
    value = []
    for c in range(t):
        plus, minus = seed.samples[j][c], seed.samples[j+m][c]
        value.extend(((plus+minus)*inverse2 % P,
                      (plus-minus)*pow(2*rho, -1, P) % P))
    eta = rho*rho % P
    maps = []
    for c in range(t):
        for parity in (0, 1):
            maps.append(tuple(pow(eta, i//2, P) if k == c and i % 2 == parity else 0
                              for k in range(t) for i in range(n)))
    return tuple(value), maps


def transport(seed, y, n, t, omega):
    """Divide by the known F-linear embedding y, retaining corrupted data."""
    samples, incompatible = [], 0
    m = n//2
    image_seed = Seed("embedding", tuple(tuple(evaluate(y[c*n:(c+1)*n],
                         pow(omega, 2*j+1, P)) for c in range(t)) for j in range(n)))
    for j in range(m):
        image, _ = local_data(image_seed, j, n, t, omega)
        value, _ = local_data(seed, j, n, t, omega)
        pivot = next(i for i, x in enumerate(image) if x)
        scalar = value[pivot] * pow(image[pivot], -1, P) % P
        incompatible += any((a-scalar*b) % P for a, b in zip(value, image))
        samples.append((scalar,))
    return Seed(seed.name + "/transport", tuple(samples), seed.scale), incompatible


def decode_round(n, t, omega, basis, physical, seeds, shell, stats):
    """All local fibres are tried; shell is used ONLY for independent checks."""
    m, found = n//2, {}
    assert P > CAP**m  # small wedges vanishing at this prime vanish in F
    for seed in seeds:
        source_errors = None
        if seed.scale is not None:
            assert seed.target in shell
            source_errors = sum(any(sample[c] != seed.scale*evaluate(
                seed.target[c*n:(c+1)*n], pow(omega, 2*h+1, P)) % P for c in range(t))
                for h, sample in enumerate(seed.samples))
            assert source_errors < n//2
        for j in range(m):
            value, maps = local_data(seed, j, n, t, omega)
            if not any(value):
                stats["zero_pairs"] += 1
                continue
            pivot = next(i for i, x in enumerate(value) if x)
            rows = [tuple((value[pivot]*a-value[i]*b) % P
                          for a, b in zip(maps[i], maps[pivot]))
                    for i in range(2*t) if i != pivot]
            local = basis
            for row in rows:
                local = kernel_mod_row(local, row)
            assert abs(int(local.det())) == abs(int(basis.det())) * P**(2*t-1)
            stats["hnf_local_lattices"] += 1

            integer_rows = (physical * local).transpose()
            reduced, change = integer_rows.lll(transform=True)
            assert reduced == change * integer_rows and abs(int(change.det())) == 1
            small = [i for i in range(reduced.nrows())
                     if 0 < sum(int(reduced[i, k])**2 for k in range(reduced.ncols())) <= CAP]
            # Known complete shell checks the fixture substitute's success/failure.
            hits = [v for v in shell if all(sum(a*b for a, b in zip(row, v)) % P == 0
                                           for row in rows)]
            assert bool(small) == bool(hits), "LLL fixture substitute missed a planted short word"
            if not small:
                stats["fixture_verified_nope"] += 1
                continue
            stats["short_local_branches"] += 1
            stats["tied_short_rows"] += len(small) > 1
            i = min(small, key=lambda h: tuple(int(reduced[h, k]) for k in range(reduced.ncols())))
            y = vec(local * col([int(change[i, k]) for k in range(change.ncols())]))
            assert y in hits
            embedding = columns([rotate(y, n, t, 2*k) for k in range(m)])
            key = tuple(int(x) for row in hnf(embedding).tolist() for x in row)
            if key in found:
                continue
            line = saturate_line(basis, embedding)
            assert line == hnf(embedding), "fixture requires a full child power basis"
            child_physical = physical * embedding
            assert child_physical.transpose() * child_physical == CAP * identity(m)
            child_shell = pullbacks(embedding, shell)
            assert len(child_shell) == 2*m
            child_seed, incompatible = transport(seed, y, n, t, omega)
            if seed.scale is not None:
                targets = pullbacks(embedding, (seed.target,))
                assert len(targets) == 1  # actual planted F-line containment
                child_seed.target = targets[0]
                errors = sum(sample[0] != seed.scale*evaluate(child_seed.target,
                    pow(omega*omega % P, 2*h+1, P)) % P
                    for h, sample in enumerate(child_seed.samples))
                # A bad source root can corrupt its child fibre.  Majority
                # need not persist indefinitely; no third round is claimed.
                assert errors <= source_errors
                stats["transport_errors"].append(errors)
            stats["transport_incompatible"].append(incompatible)
            found[key] = (m, 1, omega*omega % P, identity(m),
                          child_physical, [child_seed], child_shell)
    return list(found.values())


def brute_shell(n, t):
    """Independent complete physical coefficient ball q<=5 (small cases only)."""
    d, hits = n*t, set()
    tested = 0
    def test(v):
        nonlocal tested
        tested += 1
        if native_member(v, n, t):
            hits.add(v)
    for weight in range(1, 6):
        for support in combinations(range(d), weight):
            for signs in product((-1, 1), repeat=weight):
                v = [0]*d
                for i, s in zip(support, signs):
                    v[i] = s
                test(tuple(v))
    for i in range(d):
        for sign in (-2, 2):
            v = [0]*d; v[i] = sign
            test(tuple(v))
            for j in range(d):
                if i != j:
                    for s in (-1, 1):
                        u = v.copy(); u[j] = s
                        test(tuple(u))
    _, expected = principal_basis(n, t)
    assert hits == set(expected) and all(energy(v) == CAP for v in hits)
    return tested


def run_case(n, t):
    started = perf_counter()
    omega = pow(3, (P-1)//(2*n), P)
    assert pow(omega, n, P) == P-1 and gcd(P, 2**n+1) == 1
    basis, shell = principal_basis(n, t)
    assert abs(int(basis.det())) == (2**n+1)**t
    target, scale = shell[0], P-17
    samples = [[scale*evaluate(target[c*n:(c+1)*n], pow(omega, 2*j+1, P)) % P
                for c in range(t)] for j in range(n)]
    errors = n//4-1
    corrupt = [0, n//2] + list(range(1, errors-1))
    for j in corrupt:
        if j in (0, n//2):
            samples[j] = [0]*t
        else:
            samples[j][0] = (samples[j][0]+12345+j) % P
    assert len(corrupt) == errors < n//2
    good = Seed("planted-corrupted", tuple(map(tuple, samples)), scale, target)
    distractor = Seed("constant-not-in-input", tuple((1,) + (0,)*(t-1) for _ in range(n)))
    stats = dict(hnf_local_lattices=0, zero_pairs=0, fixture_verified_nope=0,
                 short_local_branches=0, tied_short_rows=0,
                 transport_errors=[], transport_incompatible=[])
    states = [(n, t, omega, basis, identity(n*t), [distractor, good], shell)]
    dimensions = []
    for _ in range(2):
        children = []
        for state in states:
            children.extend(decode_round(*state, stats))
        states = children
        assert states
        dimensions.append(sorted(state[0] for state in states))
    for degree, rank, _, _, embedding, _, final_shell in states:
        assert len(pullbacks(embedding, (target,))) == 1
        for v in final_shell:
            physical = vec(embedding * col(v))
            assert energy(physical) == CAP and native_member(physical, n, t)
    assert stats["fixture_verified_nope"] and stats["zero_pairs"] and stats["tied_short_rows"]
    print(f"n={n}, rank={t}: PASS; corruption={errors}/{n}, "
          f"child degrees={dimensions}, local HNF/LLL calls={stats['hnf_local_lattices']}, "
          f"verified NOPE={stats['fixture_verified_nope']}, "
          f"zero pairs={stats['zero_pairs']}, tied branches={stats['tied_short_rows']}, "
          f"transport errors={stats['transport_errors']}, "
          f"seconds={perf_counter()-started:.2f}")


def main():
    assert 553 < 2**256 and pow(3, (P-1)//2, P) == P-1  # Proth primality certificate
    brute = sum(brute_shell(n, t) for n, t in ((4, 1), (4, 2), (16, 1)))
    run_case(16, 1)
    run_case(32, 2)
    print(f"PASS: auxiliary prime {P.bit_length()} bits; {brute} independently "
          "enumerated small-ball words; two exact conductor rounds per fixture. "
          "Lists are planted; LLL is a fixture substitute for B(b).")


if __name__ == "__main__":
    main()
