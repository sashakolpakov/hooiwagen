"""Acquire native words by independent automorphisms of actual conductor halves."""

from collections import Counter, defaultdict

from flint import fmpq_poly, fmpz, fmpz_poly, nmod_poly
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from lower_field_unit_arm_join import shift, unit_actions, unit_orbit
from native_relative_mode_agreement import first_shell_audit


def conjugate(word, e):
    m = len(word)
    result = [0] * m
    for i, x in enumerate(word):
        j = i * e % (2 * m)
        result[j % m] = x if j < m else -x
    return tuple(result)


def field_norm(word):
    m = len(word)
    modulus = fmpz_poly([1] + [0] * (m - 1) + [1])
    return abs(int(fmpz_poly(list(word)).resultant(modulus)))


def root_at_prime(word, prime):
    m = len(word)
    modulus = nmod_poly([1] + [0] * (m - 1) + [1], prime)
    common = nmod_poly(list(word), prime).gcd(modulus)
    assert common.degree() == 1 and common[1] == 1
    return int(-common[0])


def quotient_denominator(target, source):
    m = len(target)
    modulus = fmpq_poly([1] + [0] * (m - 1) + [1])
    common, inverse, _ = fmpq_poly(list(source)).xgcd(modulus)
    assert common == 1
    return int(((fmpq_poly(list(target)) * inverse) % modulus).denom())


def common_angle(sources, cap, p, omega, m):
    """Use the input native coefficient in a single lower-field gcd for both arms."""
    theta = omega * omega % p
    modulus = nmod_poly([1] + [0] * (m - 1) + [1], p)
    angles = [(e, pow(theta, e, p)) for e in range(1, 2 * m, 2)]
    records = [(v, energy(v), nmod_poly(list(v), p)) for v in sources if 0 < energy(v) < cap]
    result = set()
    comparisons = 0
    for a, qa, ap in records:
        for b, qb, bp in records:
            if qa + qb > cap:
                continue
            comparisons += 1
            common = (ap + omega * bp).gcd(modulus)
            if common.degree() == 0:
                continue
            for e, root in angles:
                if common(root) == 0:
                    word = tuple(v for pair in zip(conjugate(a, e), conjugate(b, e)) for v in pair)
                    assert not evaluate(word, omega, p)
                    result.add(word)
    return result, comparisons


def assemble(sources, cap, p, omega, m, use_units, use_galois):
    theta = omega * omega % p
    rotations = {pow(theta, i, p): i for i in range(2 * m)}
    assert len(rotations) == 2 * m
    angles = range(1, 2 * m, 2) if use_galois else (1,)
    actions = {j: unit_actions(m, j) for j in range(1, m // 2)} if use_units else {}
    bins = defaultdict(set)
    for source in sorted(set(sources)):
        for unit, h in unit_orbit(source, actions, cap, True):
            for e in angles:
                a = conjugate(h, e)
                residue = evaluate(a, theta, p)
                if residue:
                    bins[pow(residue, 2 * m, p)].add((a, unit != (0, 0), residue, energy(a)))
    found = set()
    comparisons = 0
    admitted = 0
    for key, left in bins.items():
        for a, _, u, qa in left:
            for b, _, v, qb in bins.get(-key % p, ()):
                comparisons += 1
                if qa + qb > cap:
                    continue
                j = rotations[-u * pow(omega * v, -1, p) % p]
                word = tuple(x for pair in zip(a, shift(b, j)) for x in pair)
                assert not evaluate(word, omega, p) and energy(word) == qa + qb
                admitted += 1
                found.add(word)
    summary = {
        'keys': len(bins), 'records': sum(map(len, bins.values())),
        'compared': comparisons, 'accepted': admitted,
        'distinct': dict(sorted(Counter(map(energy, found)).items())),
    }
    return found, summary


def main():
    n, p, omega = 64, 67073, 1266
    m = n // 2
    rows = [tuple(map(int, g)) for g in reduce_rows(native_basis(n, p, omega), 0.75)]
    cap = min(map(energy, rows))
    indexed = {
        (i, parity): g[parity::2] for i, g in enumerate(rows) if energy(g) > cap
        for parity in (0, 1) if any(g[parity::2])
    }
    sources = set(indexed.values())
    assert cap == 5 and len(sources) == 114
    paired_gcd, calls = common_angle(sources, cap, p, omega, m)
    example = tuple(int(i in (3, 26)) - int(i in (29, 49)) for i in range(n))
    assert example in paired_gcd
    assert conjugate(indexed[20, 0], 13) == example[::2]
    assert conjugate(indexed[49, 0], 13) == example[1::2]
    print('single shared angle, zero phase: gcd calls', calls, 'distinct', Counter(map(energy, paired_gcd)))
    outputs = {}
    for use_units, use_galois in ((False, False), (True, False), (False, True), (True, True)):
        found, summary = assemble(sources, cap, p, omega, m, use_units, use_galois)
        outputs[use_units, use_galois] = found
        print(f'units={use_units}, Galois={use_galois}: {summary}')
    bare_galois = outputs[False, True]
    target = min(bare_galois, key=lambda f: (energy(f), f))
    assert energy(target) == 4
    outgoing = [(int(ell), int(e)) for ell, e in fmpz(field_norm(target)).factor()]
    foreign, = [ell for ell, e in outgoing if ell not in (2, p)]
    foreign_root = root_at_prime(target, foreign)
    assert (foreign, foreign_root) == (48779777, 27635174)
    assert all(field_norm(g) % foreign for g in (*rows, *sources))
    print('recovered K norm factorization', outgoing, 'new prime and root', (foreign, foreign_root))

    # Independent audit follows all four blind constructors and the factor readout.
    checked, truth = first_shell_audit(n, p, omega)
    assert checked == 341504 and {shift(target, j) for j in range(2 * n)} == truth
    assert len(bare_galois & truth) == 39 and len(outputs[True, True] & truth) == 55
    assert not (outputs[True, False] & truth)
    assert all(field_norm(f) == field_norm(target) for f in truth)
    assert paired_gcd <= bare_galois
    physical = tuple(-int(i in (0, 18, 41)) + int(i == 44) for i in range(n))
    assert physical in truth
    triple, single = physical[::2], physical[1::2]
    assert energy(triple) == 3 and energy(single) == 1
    N = field_norm(triple)
    factors = [(int(ell), int(e)) for ell, e in fmpz(N).factor()]
    assert factors == [(193, 1), (257, 1)]
    primes = [ell for ell, _ in factors]
    roots = tuple(root_at_prime(triple, ell) for ell in primes)
    assert roots == (160, 246)
    assert all(sorted((field_norm(f[::2]), field_norm(f[1::2]))) == [1, N] for f in truth)
    assert 7 == sum(field_norm(g) == 1 for g in sources)
    print('triple norm', N, 'target labels', roots)
    matches = {}
    for (i, parity), g in indexed.items():
        if field_norm(g) != N:
            continue
        at = tuple(root_at_prime(g, ell) for ell in primes)
        assert quotient_denominator(triple, g) == N
        per_prime = [
            [e for e in range(1, 2 * m, 2) if pow(root, e, ell) == a]
            for root, ell, a in zip(roots, primes, at)
        ]
        assert all(len(es) == 1 for es in per_prime)
        angles = tuple(es[0] for es in per_prime)
        integral = [e for e in range(1, 2 * m, 2) if quotient_denominator(triple, conjugate(g, e)) == 1]
        assert integral == ([angles[0]] if angles[0] == angles[1] else [])
        matches[i, parity] = angles
        print('source', (i, parity), 'prime labels', at, 'aligning exponents', angles)
    assert matches == {(39, 1): (23, 23), (43, 1): (45, 51), (49, 0): (13, 13), (62, 0): (41, 41)}


if __name__ == '__main__':
    main()
