"""Exact local Cayley peak programming and CRT readout in Q(zeta_8).

Run: python check.py (SymPy, python-flint, and PARI/GP on PATH).
--sites prints the local matrices, adjugate columns and all peak labels.
The targeted local pencils explicitly use the planted generator at each
site. The decoder receives only (prime, residue root, source-reading
table) rows; it receives neither the target, the pencils, nor the ideal.
"""

from argparse import ArgumentParser
from ast import literal_eval
from hashlib import sha256
from math import gcd, isqrt, prod
from subprocess import run

from flint import arb, ctx
from sympy import Matrix, eye, nextprime, zeros


N = 4
J = Matrix([[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])


def spectral_peaks(p, steps, cosine):
    # The sorted absolute residue signature certifies all ties symbolically.
    labels = {}
    for k in range(1, p):
        r = [(k * s) % p for s in steps]
        signature = tuple(sorted(min(v, p - v) for v in r))
        labels.setdefault(signature, []).append(k)
    values = {sig: sum(cosine[v] for v in sig) / N for sig in labels}
    first = max(values, key=lambda sig: float(values[sig].mid()))
    assert all(values[first] > value for sig, value in values.items() if sig != first)
    result = tuple(labels[first])
    assert len(result) == 2 * N
    return result


def eigenvalue_program(p, roots, target, product_needed):
    # In degree four the three nonzero eigenvalues are 1, j, P/j.
    others = [w for w in roots if w != target]
    for j in range(2, p):
        last = product_needed * pow(j, -1, p) % p
        if last not in (1, j):
            return {target: 0, **dict(zip(others, (1, j, last)))}
    raise AssertionError("no permissible product assignment")


def decode(tables):
    # Interpolate via the primitive residue idempotents and CRT each of
    # the N ordinary coefficients. No symbol-wise phase is selected.
    modulus = 1
    z = [0] * N
    for p, by_root in tables.items():
        assert len(by_root) == N
        local = [0] * N
        for w, readings in by_root.items():
            powers = {pow(v, 2 * N, p) for v in readings}
            assert len(powers) == 1
            value = powers.pop()
            for i in range(N):
                local[i] += value * pow(N, -1, p) * pow(w, -i, p)
        inv = pow(modulus, -1, p)
        for i in range(N):
            z[i] += modulus * ((local[i] - z[i]) * inv % p)
        modulus *= p
    z = tuple((v + modulus // 2) % modulus - modulus // 2 for v in z)
    polynomial = "+".join(f"({v})*y^{i}" for i, v in enumerate(z))
    script = (f"K=nfinit(y^4+1);z=Mod({polynomial},y^4+1);"
              "rr=nfroots(K,x^8-z);"
              "print(vector(#rr,i,vector(4,j,polcoef(lift(rr[i]),j-1,y))))\n")
    answer = run(["gp", "-fq"], input=script, text=True, capture_output=True, check=True)
    assert not answer.stderr.strip(), answer.stderr
    roots = sorted(tuple(w) for w in literal_eval(answer.stdout.strip()))
    for w in roots:
        multiplication = sum((w[i] * J**i for i in range(N)), zeros(N))
        assert tuple((multiplication**(2 * N)).col(0)) == z
    return modulus, z, roots


def main(verbose):
    ctx.prec = 128
    generator = 128 * eye(N) + J
    d = int(generator.det())
    B = 128**2 + 1
    assert d == 128**4 + 1 and 2 * 127**2 > B
    # Every capped source word has |sigma w| <= sqrt(4B), independent
    # of its ideal or of the planted generator. Use this stronger bound.
    arch_bound = isqrt(N * B) + 1
    primes, modulus, p = [], 1, 32
    while modulus <= 2 * arch_bound**(2 * N):
        p = int(nextprime(p))
        if p % (2 * N) == 1 and gcd(p, d) == 1:
            primes.append(p)
            modulus *= p
    assert modulus > 2 * 129**8
    source_roots = [(generator * J**j).col(0) for j in range(2 * N)]
    modes = ("coherent", "targeted")
    tables = {mode: {} for mode in modes}
    hits = {mode: 0 for mode in modes}
    digest = sha256()
    print(f"n={N} index={d} cap={B} precision_bits={ctx.prec}")
    print("p | canonical peak representative | coherent matching roots | targeted matching sites")
    for p in primes:
        roots = [w for w in range(1, p) if pow(w, N, p) == p - 1]
        cosine = [(arb(2 * j) / p).cos_pi() for j in range(p // 2 + 1)]
        canonical = min(spectral_peaks(p, [pow(roots[0], -i, p) for i in range(N)], cosine))
        projectors = {
            w: sum((pow(w, -i, p) * J**i for i in range(N)), zeros(N)) * pow(N, -1, p) % p
            for w in roots
        }
        matches = {mode: [] for mode in modes}
        for mode in modes:
            tables[mode][p] = {}
            for w in roots:
                target = (128 + w) % p
                if mode == "coherent":
                    shift = -w * pow(d, -1, p) % p
                    F = (shift * d * eye(N) + J) % p
                    eigenvalues = {v: (v - w) % p for v in roots}
                else:
                    shift = 0
                    needed = d * N * canonical * pow(target, -1, p) % p
                    eigenvalues = eigenvalue_program(p, roots, w, needed)
                    F = sum((eigenvalues[v] * projectors[v] for v in roots), zeros(N)) % p
                steps = tuple(int(a % p) for a in F.adjugate().col(0))
                product_other = prod(eigenvalues[v] for v in roots if v != w) % p
                assert steps == tuple(product_other * pow(N, -1, p) * pow(w, -j, p) % p
                                      for j in range(N))
                peak = spectral_peaks(p, steps, cosine)
                evaluation = Matrix([[pow(w, j, p) for j in range(N)]])
                assert evaluation * F % p == zeros(1, N)
                root_labels = {(target * pow(w, j, p) * pow(d, -1, p)) % p
                               for j in range(2 * N)}
                for j, original in enumerate(source_roots):
                    label = target * pow(w, j, p) * pow(d, -1, p) % p
                    difference = original - d * label * eye(N).col(0)
                    # The nonzero adjugate gives rank three modulo p, so
                    # membership in the image is exactly this one equation.
                    assert (evaluation * difference)[0] % p == 0
                assert len(root_labels) == 2 * N
                assert root_labels == set(peak) or root_labels.isdisjoint(peak)
                if root_labels == set(peak):
                    matches[mode].append(w)
                tables[mode][p][w] = tuple(sorted(d * k % p for k in peak))
                row = (p, w, mode, shift, list(map(int, F)), steps, peak, tuple(sorted(root_labels)))
                digest.update((repr(row) + "\n").encode())
                if verbose:
                    print(row)
            hits[mode] += len(matches[mode])
        assert len(matches["targeted"]) == N
        print(p, canonical, matches["coherent"], len(matches["targeted"]), sep=" | ")
    print(f"modulus={modulus} universal_power_coefficient_bound={arch_bound**8}")
    print(f"full_site_rows_sha256={digest.hexdigest()}")
    expected = sorted(tuple(v) for v in source_roots)
    for mode in modes:
        got_modulus, z, roots = decode(tables[mode])
        assert got_modulus == modulus
        repriced = []
        for w in roots:
            source = generator.inv() * Matrix(w)
            if all(v.is_Integer for v in source):
                repriced.append((w, sum(v*v for v in w)))
        if mode == "targeted":
            assert z == tuple((generator**8).col(0)) and roots == expected
            assert len(repriced) == 8 and all(grade == B for _, grade in repriced)
        else:
            assert z[1:] == (0, 0, 0) and not any(grade <= B for _, grade in repriced)
        print(f"{mode}: matching_sites={hits[mode]}/{N*len(primes)} CRT={z} "
              f"field_roots={len(roots)} repriced={repriced}")
    print("Targeted tables used the known g(omega). The pencils were checked locally; "
          "the CRT decoder used only the tables.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sites", action="store_true")
    main(parser.parse_args().sites)
