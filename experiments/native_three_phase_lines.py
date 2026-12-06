"""Price native lines inferred from three conjugation phases, then audit shortest words."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from flint import fmpq_poly
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_relative_mode_agreement import first_shell_audit
from paired_foreign_views import rotate
from synthetic_gaussian_pairing import reference_audit


def coefficients(f, m):
    den = int(f.denom())
    return tuple(int(f[i] * den) for i in range(m)), den


def conjugate(f, m):
    return fmpq_poly([f[0]] + [-f[m-i] for i in range(1, m)])


def divide(a, b, modulus):
    gcd_poly, s, _ = b.xgcd(modulus)
    assert gcd_poly == 1
    return a * s % modulus


def menu(m, p, theta, panel, modulus):
    y = fmpq_poly([0, 1])
    roots = [y ** k % modulus for k in range(2*m)]
    phase = {}
    by_reading = defaultdict(list)
    indices = (0, 1, 3, 5, 7) if panel else (0,)
    if panel:
        assert m == 4
        # First auxiliary splitting prime q = 1 (mod 2m), distinct from p.
        q = 1 + 2*m
        while q == p or any(q % d == 0 for d in range(2, isqrt(q)+1)):
            q += 2*m
        assert q == 2**m + 1 == 17
        split_roots = {v for v in range(q) if pow(v, m, q) == q-1}
        assert len(split_roots) == 4
        assert all(sum((2+pow(v, s, q)) % q == 0 for s in indices[1:]) == 1 for v in split_roots)
    for s in indices:
        lam = 2 + roots[s] if s else roots[0]
        base = divide(lam, conjugate(lam, m), modulus)
        for k, z in enumerate(roots):
            h = base * z % modulus
            coeff, den = coefficients(h, m)
            reading = evaluate(coeff, theta, p) * pow(den, -1, p) % p
            assert reading
            phase[s, k] = h
            by_reading[reading].append((s, k))
    assert len({coefficients(h, m) for h in phase.values()}) == len(phase)
    return roots, phase, by_reading


def acquire(m, p, omega, gammas, panel):
    modulus = fmpq_poly([1] + [0]*(m-1) + [1])
    theta = omega * omega % p
    roots, phase, by_reading = menu(m, p, theta, panel, modulus)
    inverse = {key: conjugate(h, m) for key, h in phase.items()}
    inverse_reading = {x: pow(x, -1, p) for x in by_reading}
    chart_lines = defaultdict(set)
    work = Counter()
    for g in gammas:
        gamma = roots[g]
        gg = pow(theta, g, p)
        ig = pow(gg, -1, p)
        assert gg != omega
        for x1, x2 in product(by_reading, repeat=2):
            work['residue probes'] += 1
            den = (ig * inverse_reading[x2] - omega * inverse_reading[x1]) % p
            if not den:
                continue
            x3 = (gg - omega) * pow(den, -1, p) % p
            for k1, k2, k3 in product(by_reading[x1], by_reading[x2], by_reading.get(x3, ())):
                a = 1 - phase[k3] * inverse[k1] % modulus
                b = gamma - phase[k3] * roots[-g] * inverse[k2] % modulus
                if not a or not b:
                    work['zero coefficient triples'] += 1
                    continue
                ratio = divide(-b, a, modulus)
                work['nondegenerate triples'] += 1
                vec, scale = coefficients(ratio, m)
                chart_lines[vec, scale].add((g, k1, k2, k3))
    return chart_lines, phase, roots, modulus, work


def anchored_disk(m, cap):
    """Every nonzero signed rotation orbit has a representative positive at site zero."""
    def visit(i, rem, sites):
        if i == m:
            yield sites
            return
        bound = isqrt(rem)
        for x in range(1 if i == 0 else -bound, bound+1):
            next_sites = sites + ((i, x),) if x else sites
            yield from visit(i+1, rem-x*x, next_sites)
    return list(visit(0, cap, ()))


def select(n, p, omega, cap, gammas, panel):
    m = n//2
    lines, phase, roots, modulus, work = acquire(m, p, omega, gammas, panel)
    phase_ids = {coefficients(h, m): key for key, h in phase.items()}
    work['distinct lines'] = len(lines)
    records = {}
    disk = anchored_disk(m, cap-1) if lines else []
    for (vec, scale), charts in lines.items():
        shifts = [rotate(vec, t) for t in range(m)]
        for sites in disk:
            work['anchored scalar prices'] += 1
            b = [0] * m
            a = [0] * m
            for i, value in sites:
                b[i] = value
                for j, c in enumerate(shifts[i]):
                    a[j] += value*c
            if any(c % scale for c in a):
                continue
            a = [c//scale for c in a]
            if energy(a) + energy(b) > cap:
                continue
            assert any(a)
            work['original residue checks'] += 1
            if (evaluate(a, omega**2, p) + omega*evaluate(b, omega**2, p)) % p:
                continue
            # Price the saturated line first. Check the literal three phase readings afterward.
            pa, pb = fmpq_poly(a), fmpq_poly(b)
            def lookup(w):
                return phase_ids.get(coefficients(divide(w, conjugate(w, m), modulus), m)) if w else None
            h1, h2 = lookup(pa), lookup(pb)
            literal = []
            for g in sorted({item[0] for item in charts}):
                h3 = lookup((pa + roots[g]*pb) % modulus)
                if (g, h1, h2, h3) in charts:
                    literal.append((g, h1, h2, h3))
            for t in range(2*m):
                w = tuple(x for d in zip(rotate(a, t), rotate(b, t)) for x in d)
                assert evaluate(w, omega, p) == 0
                # The phase menus contain every root-of-unity multiple.
                records[w] = records.get(w, False) or bool(literal)
    return records, work


def fixture(n, p, omega, gammas, panel):
    cap = min(map(energy, reduce_rows(native_basis(n, p, omega), .75)))
    words, work = select(n, p, omega, cap, gammas, panel)
    print('input', (n, p, omega), 'cap', cap, 'gamma count', len(gammas), '17 panel', panel,
          'work', dict(work), 'output energies', dict(Counter(map(energy, words))),
          'literal witnesses', sum(words.values()))
    return words


def run():
    n, p, omega = 64, 70529, 60389
    two = fixture(n, p, omega, (0, 16), False)
    all_g = fixture(n, p, omega, range(n), False)
    checked, mins = first_shell_audit(n, p, omega)
    assert checked == 341504 and len(mins) == 128
    assert len(two) == 64 and set(two) < mins and set(all_g) == mins
    assert all(two.values()) and all(all_g.values())
    n, p, omega = 8, 449, 349
    bare = fixture(n, p, omega, (0, 2), False)
    with_panel = fixture(n, p, omega, (0, 2), True)
    all_small, half_count = reference_audit(n, p, omega, 7)
    assert not bare and len(all_small) == 32 and {energy(f) for f in all_small} == {7}
    assert len(with_panel) == 8 and all(with_panel.values()) and set(with_panel) <= all_small
    w = (-1, -2, -1, 1, 0, 0, 0, 0)
    assert w in with_panel
    print('independent audits', checked, 'nonzero words below four excluded in degree 64;',
          half_count, 'words per physical half in degree 8;', len(all_small), 'degree-8 minima')


if __name__ == '__main__':
    run()
