#!/usr/bin/env python3
"""Exact metric selection and mixed recovery on one conductor fixture.

Run: python3 experiments/conductor_metric_cut.py
Standard library only.  This implements central cuts on ONE supplied affine
metric slice, not a general ellipsoid implementation or a uniform chart finder.
The lower cap queries use a proved complete finite catalogue for this fixture.
"""

from fractions import Fraction as F
from itertools import combinations, product
from time import perf_counter


N, M, PRIME, ROOT = 16, 8, 97, 19
RANK, THRESHOLD, EPS = 3, F(2), F(1, 32)


def unit(size, index, sign=1):
    return tuple(F(sign if i == index else 0) for i in range(size))


def rotate(v, degree, rank, steps=1):
    result = list(v)
    for _ in range(steps % (2*degree)):
        result = sum(([-result[(c+1)*degree-1]] + result[c*degree:(c+1)*degree-1]
                      for c in range(rank)), [])
    return tuple(result)


def norm(v):
    return sum(x*x for x in v)


def determinant(columns):
    a = [list(row) for row in zip(*columns)]
    result = F(1)
    for j in range(len(a)):
        pivot = next(i for i in range(j, len(a)) if a[i][j])
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            result = -result
        value = a[j][j]
        result *= value
        for i in range(j+1, len(a)):
            factor = a[i][j]/value
            for k in range(j+1, len(a)):
                a[i][k] -= factor*a[j][k]
    return result


GLUE = tuple([F(1, 2)]*M + [F(-1, 2)]*M + [F(0)]*M)


def lower_member(v):
    if len(v) != RANK*M or any(x.denominator != 1 for x in v[2*M:]):
        return False
    return (all(x.denominator == 1 for x in v[:2*M]) or
            all(x.denominator == 2 for x in v[:2*M]))


def residue(v):
    """Exact coordinates of A/pi A in F_2^3."""
    assert lower_member(v)
    fractional = int(v[0].denominator == 2)
    integral = tuple(a-fractional*b for a, b in zip(v, GLUE))
    assert all(x.denominator == 1 for x in integral)
    return (fractional, int(sum(integral[:2*M])) % 2,
            int(sum(integral[2*M:])) % 2)


def q_lower(v, s):
    return s*norm(v[:2*M]) + norm(v[2*M:])


def inner_lower(a, b, s):
    return s*sum(x*y for x, y in zip(a[:2*M], b[:2*M])) + sum(
        x*y for x, y in zip(a[2*M:], b[2*M:]))


def parent(a, b):
    return tuple(value for c in range(RANK) for j in range(M)
                 for value in (a[c*M+j], b[c*M+j]))


def q_parent(v):
    third = v[2*N:]
    difference = tuple(a-b for a, b in zip(third, rotate(third, N, 1)))
    return norm(v[:2*N]) + 3*norm(third) + 32*norm(difference)


def evaluate(v):
    return sum((x.numerator*pow(x.denominator, -1, PRIME) % PRIME)*pow(ROOT, j, PRIME)
               for j, x in enumerate(v)) % PRIME


def parent_member(v):
    a = tuple(v[c*N+2*j] for c in range(RANK) for j in range(M))
    b = tuple(v[c*N+2*j+1] for c in range(RANK) for j in range(M))
    return (lower_member(a) and lower_member(b) and
            (evaluate(v[N:2*N])-ROOT*evaluate(v[:N])) % PRIME == 0)


def verify_lower_structure():
    """Actual bases and indices justify the coset descriptions and minima."""
    size = RANK*M
    basis = [GLUE] + [unit(size, j) for j in range(1, size)]
    pi_basis = [tuple(a-b for a, b in zip(v, rotate(v, M, RANK))) for v in basis]
    assert abs(determinant(basis)) == F(1, 2)
    assert abs(determinant(pi_basis)/determinant(basis)) == 2**RANK
    assert all(residue(v) == (0, 0, 0) for v in pi_basis)
    assert {residue(GLUE), residue(unit(size, 1)), residue(unit(size, 2*M))} == {
        (1, 0, 0), (0, 1, 0), (0, 0, 1)}
    assert all(residue(rotate(v, M, RANK)) == residue(v) for v in basis)
    # Thus pi A is exactly the integral triples whose first two row parity
    # sums agree, and whose third row parity sum is zero.  A's other coset
    # has 2m half-integral entries, so its first-two-row energy is >=m*s/2.
    return basis


def exact_minima(s):
    """For 0<s<=1: fractional points cost >=4s; pi A excludes every unit."""
    assert 0 < s <= 1
    d_witness = unit(RANK*M, 0)
    h_witness = tuple(a+b for a, b in zip(d_witness, unit(RANK*M, M)))
    assert residue(h_witness) == (0, 0, 0)
    assert q_lower(d_witness, s) == s
    assert q_lower(h_witness, s) == 2*s
    # Integral nonzero points cost >=s.  In pi A they have at least two
    # unit contributions, each cost >=s.  The displayed witnesses attain both.
    return s, 2*s, d_witness, h_witness


def choose_metric():
    """Apply CENTRAL half-interval cuts certified by exact separating witnesses."""
    lo, hi, history = F(0), F(3), []
    for _ in range(32):
        s = (lo+hi)/2
        if s > 1:
            # Ambient first-row unit: parent energy 1, split Q_s energy s.
            assert 1-s < 0
            history.append((s, "PSD", F(1)))
            hi = s                         # centralize the valid deep cut s<=1
        else:
            d, h, u, v = exact_minima(s)
            score = (1+EPS)*d + h/2
            if score < THRESHOLD:
                # F(Q)<= (1+e)Q(u)+Q(v)/2; exact minimizers give a
                # separating affine upper support.  Its positive slope is
                # (1+e)||u_12||^2+||v_12||^2/2 = 2+e.
                slope = (1+EPS)*norm(u[:2*M]) + norm(v[:2*M])/2
                boundary = THRESHOLD/slope
                assert slope == 2+EPS and s < boundary
                history.append((s, "shell", boundary))
                lo = s                     # centralize the certified deep cut
            else:
                history.append((s, "accept", score))
                return s, history
        # Validation only: the known feasible interval survives every cut.
        assert lo <= F(64, 65) <= 1 <= hi
    raise AssertionError("finite affine-slice search failed")


def list_components(s):
    d, h, _, _ = exact_minima(s)
    cap, buffer = THRESHOLD-d, THRESHOLD-d+EPS*d
    assert 16*RANK*M*EPS**2 <= 1 and cap-h/2 <= EPS*d
    # These strict bounds prove that ALL nonzero A points through the buffer
    # are integral signed coordinate units; no lattice enumeration is assumed.
    assert buffer < min(4*s, 2*s, 2)
    catalogue = tuple(unit(RANK*M, j, sign) for j in range(RANK*M) for sign in (-1, 1))
    assert all(q_lower(v, s) <= cap for v in catalogue)
    representatives, queries = [], 0
    for delta in product((0, 1), repeat=RANK):
        if not any(delta):
            continue
        stored = []
        while True:
            queries += 1
            def tilted(v):
                return q_lower(v, s) + 3*EPS/d*sum(
                    inner_lower(v, rotate(u, M, RANK, j), s)**2
                    for u in stored for j in range(M))
            eligible = [(tilted(v), v) for v in catalogue if residue(v) == delta]
            if not eligible or min(eligible)[0] > buffer:
                break  # Q_tilt>=Q and the catalogue is complete through buffer
            _, v = min(eligible)
            orbit = {rotate(v, M, RANK, j) for j in range(2*M)}
            assert not any(u in orbit for u in stored)
            stored.append(v)
            representatives.append(v)
    assert len(representatives) == RANK
    assert len({residue(v) for v in representatives}) == 2  # two orbits share a class
    return representatives, catalogue, queries


def recover(s, representatives):
    recovered, relative_hits = set(), 0
    for a, b in product(representatives, repeat=2):
        for j in range(2*M):
            x = parent(a, rotate(b, M, RANK, j))
            assert q_lower(a, s)+q_lower(b, s) <= q_parent(x)
            if parent_member(x) and 0 < q_parent(x) <= THRESHOLD:
                relative_hits += 1
                recovered.update(rotate(x, N, RANK, 2*k) for k in range(2*M))
    assert relative_hits == 2
    return recovered


def independent_small_ball():
    # Fractional blocks cost >=4.  For a nonzero integral third row u,
    # (1-zeta)u is nonzero with even coefficient-sum, hence norm^2>=2;
    # its full third-row energy is therefore >=3+32*2=67.
    # Thus every parent point through2 is an integer signed word on rows1,2.
    candidates, hits = 0, set()
    for weight in (1, 2):
        for support in combinations(range(2*N), weight):
            for signs in product((-1, 1), repeat=weight):
                v = [F(0)]*(RANK*N)
                for i, sign in zip(support, signs):
                    v[i] = F(sign)
                candidates += 1
                v = tuple(v)
                if parent_member(v):
                    hits.add(v)
    assert hits and min(map(q_parent, hits)) == THRESHOLD
    assert all(q_parent(v) == THRESHOLD for v in hits)
    assert all(any(v[c*N+2*j] for c in range(RANK) for j in range(M)) and
               any(v[c*N+2*j+1] for c in range(RANK) for j in range(M)) for v in hits)
    return hits, candidates


def main():
    started = perf_counter()
    assert pow(ROOT, N, PRIME) == PRIME-1
    verify_lower_structure()
    # Natural scalar ray s*diag(1,1,67): third-row all-ones supplies a
    # necessary PSD cut.  Its norm under (1-zeta) is exactly4.
    third = (F(1),)*N
    assert norm(tuple(a-b for a, b in zip(third, rotate(third, N, 1)))) == 4
    natural_limit = F(3*N+128, 67*N)
    assert natural_limit == F(11, 67)
    # The same coset proof gives d=s,h=2s on the natural ray: its third
    # weight is 67s, while the attaining witnesses use the first two rows.
    assert (2+EPS)*natural_limit < THRESHOLD
    s, history = choose_metric()
    assert s == F(255, 256)
    # Exact SOS certificate for the accepted full ambient PSD inequality:
    # q-Q_s(split)=(1-s)||x12||^2+2||x3||^2+32||(1-zeta)x3||^2.
    assert all(c >= 0 for c in (1-s, F(2), F(32)))
    representatives, catalogue, queries = list_components(s)
    recovered = recover(s, representatives)
    independent, checked = independent_small_ball()
    a = unit(RANK*M, 0); b = unit(RANK*M, M)
    witness = parent(a, b)
    expected = {rotate(witness, N, RANK, j) for j in range(2*N)}
    assert recovered == independent == expected and len(recovered) == 32
    print(f"PASS: exact central-cut affine slice; s={s}; {len(history)} centers "
          f"({sum(kind=='PSD' for _, kind, _ in history)} PSD cuts, "
          f"{sum(kind=='shell' for _, kind, _ in history)} minimizer cuts).")
    print(f"Natural ray: s<={natural_limit}, shell score<2. Selected metric: "
          f"d={s}, h={2*s}; {len(catalogue)} affordable components, "
          f"{len(representatives)} root orbits, {queries} exact finite cap queries.")
    print(f"Mixed recovery: 144 relative pairs checked; all32 minima have shape "
          f"(u,zeta*u,0), no pure point through2; independent ball checks={checked}; "
          f"minimum=2; seconds={perf_counter()-started:.2f}.")


if __name__ == "__main__":
    main()
