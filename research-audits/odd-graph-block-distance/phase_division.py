"""Recover an orthogonal scalar orbit from a sparse multiple using public G,J,z.

Run with no arguments for the two frozen positive holdouts. Pass --output-dir
to save returned integral axes. The solver uses real integer matrices, NumPy,
SciPy sparse multiplication and python-flint polynomial arithmetic over Q.
"""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import chain, combinations, permutations, product
from pathlib import Path
import io
import json
import math
import time

from flint import fmpq_poly
import numpy as np
from scipy.sparse import csr_matrix


HERE = Path(__file__).resolve().parent
HOLDOUT = HERE.parent / "cm-packet-audit/rounded-gs-scramble-holdout"
SEEDS = (20261206512402, 20261206512403)
INT_LIMIT = 2**62


def integer_array(a):
    a = np.asarray(a)
    if a.dtype.kind not in "iu" or a.size == 0:
        raise ValueError("expected a nonempty integer array")
    if int(a.max()) >= INT_LIMIT or int(a.min()) <= -INT_LIMIT:
        raise OverflowError("input exceeds the signed-64 execution range")
    return a.astype(np.int64, copy=False)


def row_sum_bound(a):
    largest = int(np.max(np.abs(a)))
    if a.shape[1] * largest >= INT_LIMIT:
        raise OverflowError("matrix row-sum bound exceeds the execution range")
    return int(np.max(np.sum(np.abs(a), axis=1)))


def orbit(operator, row_bound, z, n):
    z = integer_array(z)
    columns = np.empty((len(z), n), dtype=np.int64)
    value = z
    for j in range(n):
        columns[:, j] = value
        if row_bound * int(np.max(np.abs(value))) >= INT_LIMIT:
            raise OverflowError("orbit product exceeds the execution range")
        value = operator @ value
    if not np.array_equal(value, -z):
        raise ValueError("the supplied word does not have the required negacyclic action")
    return columns


def pairings(gram, gram_bound, orbit_words):
    z = orbit_words[:, 0]
    if gram_bound * int(np.max(np.abs(z))) >= INT_LIMIT:
        raise OverflowError("Gram product exceeds the execution range")
    dual = gram @ z
    if len(dual) * int(np.max(np.abs(dual))) * int(np.max(np.abs(orbit_words))) >= INT_LIMIT:
        raise OverflowError("orbit pairing exceeds the execution range")
    return orbit_words.T @ dual


def square_patterns(energy, largest=None):
    if energy == 0:
        yield ()
        return
    bound = min(math.isqrt(energy), largest if largest is not None else math.isqrt(energy))
    for a in range(bound, 0, -1):
        for rest in square_patterns(energy - a*a, a):
            yield (a,) + rest


def clique_supports(visible, size, n):
    sites = sorted(visible)

    def extend(prefix, choices, needed):
        if needed == 0:
            yield prefix
            return
        for i, a in enumerate(choices[:len(choices) - needed + 1]):
            later = [b for b in choices[i+1:] if (b-a) % n in visible]
            if len(later) >= needed-1:
                yield from extend(prefix + (a,), later, needed-1)

    yield from extend((0,), sites, size-1)


def small_correlation(sites, coefficients, n):
    result = Counter()
    for i, j in combinations(range(len(sites)), 2):
        gap = sites[j] - sites[i]
        if gap == n//2:
            continue
        value = coefficients[i] * coefficients[j]
        if gap > n//2:
            gap, value = n-gap, -value
        result[gap] += value
    return {k: v for k, v in result.items() if v}


def divide(orbit_z, sites, coefficients, modulus):
    f = [0] * (sites[-1] + 1)
    for i, a in zip(sites, coefficients):
        f[i] = a
    gcd, inverse, _ = fmpq_poly(f).xgcd(modulus)
    if gcd != 1:
        return None
    inverse %= modulus
    denominator = int(inverse.denom())
    numerators = [int(a) for a in inverse.numer().coeffs()]
    # FLINT supplies a common exact denominator. Check divisibility before narrowing
    # to machine integers, including when the inverse has hundreds of bits.
    values = []
    weight = sum(abs(a) for a in numerators)
    if weight * int(np.max(np.abs(orbit_z))) < INT_LIMIT:
        combined = orbit_z[:, :len(numerators)] @ np.array(numerators, dtype=np.int64)
        values = [int(v) for v in combined]
    else:
        for row in orbit_z:
            value = sum(a * int(v) for a, v in zip(numerators, row) if v)
            if value % denominator:
                return None
            values.append(value)
    if any(v % denominator for v in values):
        return None
    x = [v // denominator for v in values]
    if max(map(abs, x)) >= INT_LIMIT:
        raise OverflowError("result exceeds the execution range")
    return np.array(x, dtype=np.int64), denominator.bit_length()


def recover_axis(G, J, z, axis_energy=6, max_factor_energy=6, complete=False):
    """Use an integral isometric scalar action J on a rank-two dyadic module.

    Return a JSON-compatible record; 'axis' is an integer list or None.
    With complete=True the collision-row search handles all cancellations within the configured cap.
    """
    G, J, z = map(integer_array, (G, J, z))
    d = len(z)
    n = d // 2
    if n < 2 or n & (n-1) or d != 2*n or G.shape != (d,d) or J.shape != G.shape:
        raise ValueError("incompatible dyadic rank-two dimensions")
    if not np.array_equal(G, G.T) or axis_energy <= 0:
        raise ValueError("expected a positive squared axis energy and a symmetric Gram")
    gram_bound, mark_bound = row_sum_bound(G), row_sum_bound(J)
    mark = csr_matrix(J)
    oz = orbit(mark, mark_bound, z, n)
    raw = pairings(G, gram_bound, oz)
    if any(int(p) % axis_energy for p in raw):
        return {"axis": None, "status": "nonintegral normalized autocorrelation"}
    h = [int(v) // axis_energy for v in raw]
    if h[n//2] or any(h[n-j] != -h[j] for j in range(1, n//2)):
        raise ValueError("scalar orbit has inconsistent autocorrelation")
    target = {i: h[i] for i in range(1, n//2) if h[i]}
    visible = {i for i in range(1, n) if h[i]}
    mass = sum(abs(h[i]) for i in visible)
    counters = Counter({name: 0 for name in (
        "square_patterns", "mass_excluded_patterns", "supports", "signed_candidates",
        "exact_correlation_matches", "nonintegral_divisions", "integral_divisions")})
    record = {"axis": None, "factor_energy": h[0], "input_energy": int(raw[0]),
              "axis_energy": axis_energy, "nonzero_half_lags": sorted(target.items()),
              "off_diagonal_absolute_mass": mass, "search": counters}
    if not 1 <= h[0] <= max_factor_energy:
        return {**record, "status": "outside configured factor cap"}
    modulus = fmpq_poly([1] + [0] * (n-1) + [1])
    for pattern in square_patterns(h[0]):
        counters["square_patterns"] += 1
        bound = sum(pattern)**2 - h[0]
        if mass > bound:
            counters["mass_excluded_patterns"] += 1
            continue
        tight = mass == bound
        # At equality every contributing pair has visible lag and a unique
        # contribution sign. At a strict inequality only anchoring is heuristic.
        if tight:
            supports = clique_supports(visible, len(pattern), n)
        else:
            supports = ((0,) + c for c in combinations(sorted(visible), len(pattern)-1))
            if complete:
                from phase_collision_rows import anchored_supports
                supports = chain(supports, anchored_supports(n, visible, len(pattern)))
        for sites in supports:
            counters["supports"] += 1
            for magnitudes in sorted(set(permutations(pattern[1:]))):
                signs = [tuple(1 if h[s] > 0 else -1 for s in sites[1:])] if tight else \
                        product((-1, 1), repeat=len(pattern)-1)
                for sign in signs:
                    terms = (pattern[0],) + tuple(a*s for a, s in zip(magnitudes, sign))
                    counters["signed_candidates"] += 1
                    if small_correlation(sites, terms, n) != target:
                        continue
                    counters["exact_correlation_matches"] += 1
                    quotient = divide(oz, sites, terms, modulus)
                    if quotient is None:
                        counters["nonintegral_divisions"] += 1
                        continue
                    counters["integral_divisions"] += 1
                    axis, inverse_bits = quotient
                    ox = orbit(mark, mark_bound, axis, n)
                    # Test the physical identity f(J)x=z. Verify the whole orbit
                    # Gram directly, independently of the marking-isometry promise.
                    if sum(map(abs, terms))*int(np.max(np.abs(ox))) >= INT_LIMIT:
                        raise OverflowError("factor check exceeds the execution range")
                    recovered = sum((a*ox[:,j] for j, a in zip(sites, terms)), np.zeros(d, dtype=np.int64))
                    assert np.array_equal(recovered, z)
                    if gram_bound * int(np.max(np.abs(ox))) >= INT_LIMIT:
                        raise OverflowError("orbit Gram image exceeds the execution range")
                    gx = G @ ox
                    if d * int(np.max(np.abs(ox))) * int(np.max(np.abs(gx))) >= INT_LIMIT:
                        raise OverflowError("orbit Gram verification exceeds the execution range")
                    if not np.array_equal(ox.T @ gx, axis_energy * np.eye(n, dtype=np.int64)):
                        continue
                    return {**record, "axis": axis.tolist(), "status": "verified",
                            "factor": list(zip(sites, terms)), "saturated_lag_mass": tight,
                            "inverse_denominator_bits": inverse_bits,
                            "axis_nonzero_coordinates": int(np.count_nonzero(axis)),
                            "axis_maximum_coordinate": int(np.max(np.abs(axis))),
                            "orbit_gram_entries_checked": n*n}
    status = "no verified factor through cap" if complete else "no verified factor in visible-lag menu"
    return {**record, "status": status}


def load_public(path):
    payload = gzip.decompress(path.read_bytes())
    return np.load(io.BytesIO(payload), allow_pickle=False), sha256(payload).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--complete", action="store_true", help="include canceled-lag support search")
    args = parser.parse_args()
    if args.output_dir is not None:
        args.output_dir.mkdir(parents=True, exist_ok=True)
    for seed in SEEDS:
        start = time.monotonic()
        G, gh = load_public(HOLDOUT / "data" / f"{seed}.public.npy.gz")
        J, jh = load_public(HOLDOUT / "data" / f"{seed}.public-J.npy.gz")
        z, zh = load_public(HOLDOUT / "orbit-lifts" / f"{seed}.public-word.npy.gz")
        record = recover_axis(G, J, z, complete=args.complete)
        record.update(seed=seed, input_sha256={"G": gh, "J": jh, "z": zh})
        if args.output_dir is not None:
            path = args.output_dir / f"{seed}.axis.json"
            path.write_text(json.dumps(record, separators=(",", ":")) + "\n")
        report = {k: v for k, v in record.items() if k not in ("axis", "input_sha256")}
        print(json.dumps({**report, "seconds": round(time.monotonic()-start, 3)}), flush=True)


if __name__ == "__main__":
    main()
