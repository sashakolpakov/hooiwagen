"""Finite Fourier preparation of an even lane conditional on the odd payload.

Run python3 experiments/conditional_fourier_pilot.py (numpy, sympy, python-flint).
The input fixes the payload cap by native Gram-LLL and the pilot cube by an
integer inequality. Counts and norms of compatible short outputs are used
only to audit the resulting state. The small-grid control literally computes
the amplitudes of every output, for every requested residue. No hardware run.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import isqrt, lcm, prod, sqrt

import numpy as np
from flint import arb, ctx
from sympy import Matrix

from native_full_lane_join import energy, integer_ball, kernel_incumbent


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def cube_radius(p, m):
    """Largest L with sqrt(m)*L/p < p^(-1/m)/3, by exact bisection."""
    lo, hi = 0, p
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (9 * m * mid**2) ** m < p ** (2 * m - 2):
            lo = mid
        else:
            hi = mid
    return lo


@lru_cache(maxsize=None)
def payload_count(dim, cap):
    if dim == 0:
        return 1
    return sum(payload_count(dim - 1, cap - d*d)
               for d in range(-isqrt(cap), isqrt(cap) + 1))


def payload_unrank(rank, dim, cap):
    if not 0 <= rank < payload_count(dim, cap):
        raise ValueError("payload rank out of range")
    word = []
    for remaining in range(dim - 1, -1, -1):
        for digit in range(-isqrt(cap), isqrt(cap) + 1):
            count = payload_count(remaining, cap - digit*digit)
            if rank < count:
                word.append(digit)
                cap -= digit*digit
                break
            rank -= count
    return tuple(word)


def eraser(p, weights, radius):
    """Input certificate for exact nearest-plane decoding of EVERY cube bump."""
    m = len(weights)
    assert weights[0] == 1
    rows = [list(weights)] + [[p * int(i == j) for i in range(m)]
                              for j in range(1, m)]
    reduced = Matrix(rows).lll()
    assert abs(reduced.det()) == p ** (m - 1)
    basis = [tuple(map(int, reduced.row(i))) for i in range(m)]
    assert all(all((v - row[0] * h) % p == 0 for v, h in zip(row, weights))
               for row in basis)
    ortho = [tuple(map(Fraction, row))
             for row in Matrix.orthogonalize(*[reduced.row(i) for i in range(m)])]
    lengths = [dot(v, v) for v in ortho]
    assert min(lengths) > 4 * m * radius**2

    def recover(point):
        residual = list(point)
        for v, row, squared in reversed(list(zip(ortho, basis, lengths))):
            coefficient = round(dot(residual, v) / squared)
            residual = [a - coefficient*b for a, b in zip(residual, row)]
        t = (point[0] - residual[0]) % p
        return t, tuple(residual)

    # Includes positive/negative wraps and every cube corner.
    tests = 0
    for t in {0, 1, 2, p // 2, p - 1}:
        for bump in product(sorted({-radius, 0, radius}), repeat=m):
            point = tuple((t*h + u) % p for h, u in zip(weights, bump))
            assert recover(point) == (t, bump)
            tests += 1
    return min(lengths), tests, basis, ortho


def small_grid():
    p, omega, m = 17, 2, 2
    weights = (1, omega**2 % p)
    assert pow(omega, 4, p) == p - 1
    axes = np.indices((p,) * m)
    residue = sum(h * axes[i] for i, h in enumerate(weights)) % p
    roots = np.exp(2j * np.pi * np.arange(p) / p)
    largest_error = 0.0
    normalizer_error = 0.0
    states = 0
    reports = []
    # The first radius is conservative. The actual GS certificate admits the
    # nontrivial 3x3 pilot too, where its signed Fourier amplitudes change sign.
    for radius in (cube_radius(p, m), 1):
        width = 2*radius + 1
        gs, tests, _, _ = eraser(p, weights, radius)
        bumps = list(product(range(-radius, radius + 1), repeat=m))
        kernels = np.ones((p,) * m, dtype=complex)
        for index in range(m):
            kernels *= sum(roots[-u*axes[index] % p]
                           for u in range(-radius, radius + 1)) / sqrt(width)

        for shift in [(0, 0), (4, 9)]:
            labels = {}
            for t in range(p):
                for u in bumps:
                    point = tuple((v + t*h + a) % p
                                  for v, h, a in zip(shift, weights, u))
                    assert point not in labels
                    labels[point] = t
            assert len(labels) == p * width**m
            for target in range(p):
                # After reversible t-erasure keep its target-dependent phase.
                values = np.zeros((p,) * m, dtype=complex)
                for point, t in labels.items():
                    values[point] = roots[(t*target) % p] / sqrt(len(labels))
                actual = np.fft.fftn(values, norm="ortho")
                # Undo the known Fourier phase from translating the WHOLE cube.
                actual *= roots[sum(a * axes[i] for i, a in enumerate(shift)) % p]
                expected = (residue == target) * kernels / p**((m - 1) / 2)
                largest_error = max(largest_error, float(np.max(np.abs(actual-expected))))
                normalizer_error = max(normalizer_error, abs(float(np.sum(abs(actual)**2)) - 1))
                states += 1
        reports.append({"radius": radius, "bumps_per_center": len(bumps),
                        "disjoint_input_points": p*len(bumps), "gs_min_squared": str(gs),
                        "exact_eraser_checks": tests})
    assert max(largest_error, normalizer_error) < 2e-14
    return {"n": 4, "p": p, "omega": omega, "pilot_dim": m,
            "fixtures": reports, "full_complex_fft_states": states,
            "residues_per_shift": p, "largest_complex_amplitude_error": largest_error,
            "largest_squared_norm_error": normalizer_error}


def tile_data(basis, ortho, p):
    # The normalized lattice M has basis basis/p. In GS/W coordinates its
    # matrix is triangular with diagonal W and integral off-diagonal entries.
    coefficients = [dot(row, v)/dot(v, v) for i, row in enumerate(basis)
                    for v in ortho[:i]]
    width = lcm(*(x.denominator for x in coefficients))
    return width, [tuple(a/p for a in v) for v in ortho]


def small_tile():
    """Direct Fourier sum on a skew finite group of 68 elements."""
    p, h = 17, (1, 4)
    basis = [(5, 3), (1, 4)]
    matrix = Matrix(basis)
    assert matrix.det() == p and all((v-h[1]*u) % p == 0 for u, v in basis)
    gs = [tuple(map(Fraction, row))
          for row in Matrix.orthogonalize(matrix.row(0), matrix.row(1))]
    width, stars = tile_data(basis, gs, p)
    assert width == 2
    generators = [tuple(a/width for a in v) for v in stars]
    points = {}
    for k in product(range(width), repeat=2):
        for t in range(p):
            s = tuple((sum(c*v[i] for c,v in zip(k,generators)) + Fraction(t*h[i],p)) % 1
                      for i in range(2))
            assert s not in points
            points[s] = t
    assert len(points) == p*width**2
    def key(z):
        return tuple(dot(z,g) % 1 for g in generators)
    # Generate all distinct dual characters by the two ordinary physical axes.
    representatives = {key((0,0)): (0,0)}
    queue = [(0,0)]
    for z in queue:
        for dz in [(1,0), (0,1)]:
            zp = tuple(a+b for a,b in zip(z,dz))
            kz = key(zp)
            if kz not in representatives:
                representatives[kz] = zp
                queue.append(zp)
    assert len(queue) == len(points)
    in_points = list(points)
    # Negative sign convention for the transform. Input ordering, dual reps
    # and transform matrix come directly from the finitely generated group.
    transform = np.array([[np.exp(-2j*np.pi*float(dot(z,s) % 1)) for s in in_points]
                          for z in queue])/sqrt(len(points))
    largest_error = 0.0
    for target in range(p):
        state = np.array([np.exp(2j*np.pi*(points[s]*target % p)/p) for s in in_points])
        actual = transform @ state / sqrt(len(points))
        expected = [0 if dot(z,h) % p != target else
                    prod(sum(np.exp(-2j*np.pi*float(k*dot(z,g) % 1)) for k in range(width))/width
                         for g in generators) for z in queue]
        largest_error = max(largest_error, float(np.max(np.abs(actual-expected))),
                            abs(float(np.sum(abs(actual)**2))-1))
    assert largest_error < 2e-14
    return {"p":p, "width":width, "group_order":len(points), "all_targets":p,
            "max_complex_or_normalization_error":largest_error}


def as_arb(x):
    return arb(x.numerator)/x.denominator


def orthogonal_tile_probability(z, stars, width):
    probability = arb(1)
    for v in stars:
        beta = dot(z,v)
        if beta % width:
            x = as_arb(beta)
            probability *= (x.sin_pi() / (width*(x/width).sin_pi()))**2
    return probability


def enclosed(x):
    return x.str(24)


def primal_decoder(basis, even, p):
    m = len(even)
    reciprocal = Matrix(basis).inv().T*p
    primal = [tuple(map(Fraction, reciprocal.row(i))) for i in reversed(range(m))]
    assert all(all(t.denominator == 1 for t in row) and dot(row, even) % p == 0
               for row in primal)
    primal_gs = [tuple(map(Fraction, v)) for v in Matrix.orthogonalize(*map(Matrix, primal))]

    def complete(residue):
        target = [residue] + [0]*(m-1)
        for v, row in reversed(list(zip(primal_gs, primal))):
            c = round(dot(v, target)/dot(v, v))
            target = [a-c*b for a,b in zip(target, row)]
        assert dot(target, even) % p == residue
        return tuple(map(int, target))

    return min(dot(v, v) for v in primal_gs), complete


def native_replay():
    n, p, omega = 8, 3217, 279
    weights = tuple(pow(omega, i, p) for i in range(n))
    assert pow(omega, n, p) == p - 1
    even, odd = weights[::2], weights[1::2]
    m = len(even)
    incumbent = kernel_incumbent(p, weights)
    cap = energy(incumbent)
    radius = cube_radius(p, m)
    width = 2*radius + 1
    gs, eraser_checks, basis, ortho = eraser(p, even, radius)
    payloads = payload_count(m, cap)
    entry = Fraction(width**m, p**(m-1))
    # sinc(x)>=1-x^2/6 for the indicated interval, pi^2<10. The product of
    # (1-v_i) is >=1-sum v_i. This flat floor is fixed before any shell audit.
    loss = Fraction(10*width**2*cap, 6*p*p)
    assert loss < 1 and width * isqrt(cap) < p
    floor = entry * (1-loss)**2

    # A second preparation uses a full input-derived transversal. No cube
    # truncation. The basis below is on the unit torus, so beta=<b_i*,z>.
    tile_width, stars = tile_data(basis, ortho, p)
    tile_max_gs = max(dot(v,v) for v in stars)
    assert tile_width**2 > 4*cap*tile_max_gs  # centered beta recovers a cheap z
    tile_loss = Fraction(10,6)*tile_max_gs*cap
    assert tile_loss < 1
    tile_floor = (1-tile_loss)**2
    # The reciprocal, reverse GS basis for the primal kernel gives a second
    # independent pre-audit certificate: Babai recovers every compatible
    # affordable z. The linear solve below implements this baseline explicitly.
    primal_gs_min, babai_completion = primal_decoder(basis, even, p)
    assert primal_gs_min > 4*cap

    # Post-preparation audits. The large grid is never materialized.
    ctx.prec = 160
    base = arb(entry.numerator) / entry.denominator
    factors = {0: arb(1)}
    for d in range(1, isqrt(cap) + 1):
        ratio = (arb(width*d)/p).sin_pi() / (width*(arb(d)/p).sin_pi())
        factors[d] = ratio**2
    ball = list(integer_ball(m, cap))
    assert ball == [payload_unrank(j, m, cap) for j in range(payloads)]
    by_key = defaultdict(list)
    tile_weights = {}
    for z in ball:
        weight = base * prod((factors[abs(d)] for d in z), start=arb(1))
        assert weight > arb(floor.numerator)/floor.denominator
        tile_weights[z] = orthogonal_tile_probability(z,stars,tile_width)
        assert tile_weights[z] > as_arb(tile_floor)
        by_key[dot(z, even) % p].append((z, weight))
    weights_z = [w for entries in by_key.values() for _, w in entries]
    # Hull tied Arb intervals rigorously at both ends.
    p_min = arb(min(w.lower() for w in weights_z)).union(min(w.upper() for w in weights_z))
    p_max = arb(max(w.lower() for w in weights_z)).union(max(w.upper() for w in weights_z))
    counts = Counter()
    numerators = defaultdict(arb)
    tile_numerators = defaultdict(arb)
    supports = defaultdict(set)
    direct_counts = Counter()
    probes = 0
    for y in ball:
        r = -dot(y, odd) % p
        closest = babai_completion(r)
        direct_energy = energy(y)+energy(closest)
        if direct_energy <= cap:
            direct_counts[direct_energy] += 1
        for z, weight in by_key.get(-dot(y, odd) % p, ()):
            probes += 1
            q = energy(y) + energy(z)
            if q > cap:
                continue
            counts[q] += 1
            numerators[q] += weight
            tile_numerators[q] += tile_weights[z]
            assert z == closest
            supports[q].add((sum(bool(d) for d in z), sum(bool(d) for d in y)))
    independent = Counter()
    physical_visits = 0
    for word in integer_ball(n, cap):
        physical_visits += 1
        if dot(word, weights) % p == 0:
            independent[energy(word)] += 1
    assert counts == independent == direct_counts
    mu = min(q for q in counts if q > 0)
    through = sum(counts.values()) - counts[0]
    ground = numerators[mu]/payloads
    flat_ground = floor * counts[mu] / payloads
    assert cap == 12 and mu == 11 and counts[mu] == 16
    assert min(min(pair) for pair in supports[mu]) >= 2
    return {
        "input": [n, p, omega], "pilot_positions": list(range(0,n,2)),
        "native_lll_word": incumbent, "cap": cap, "radius": radius,
        "width": width, "pilot_basis_min_gs_squared": str(gs),
        "required_gs_squared": 4*m*radius**2, "exact_eraser_checks": eraser_checks,
        "uniform_odd_payloads": payloads, "payload_count_dp_cells": payload_count.cache_info().currsize,
        "full_grid_size_not_enumerated": p**m, "cube_terms_not_enumerated": p*width**m,
        "audit": {"even_ball_size": len(ball), "odd_residue_probes": len(ball),
                  "compatible_pairs_before_total_cap": probes, "physical_ball_visits": physical_visits,
                  "arb_precision_bits": ctx.prec},
        "pilot_probability_range_on_all_even_ball": [enclosed(p_min), enclosed(p_max)],
        "orthogonal_tile": {
            "W": tile_width, "finite_group_order_not_enumerated": p*tile_width**m,
            "pilot_probabilities_all_affordable": [
                enclosed(min(x.lower() for x in tile_weights.values()).union(min(x.upper() for x in tile_weights.values()))),
                enclosed(max(x.lower() for x in tile_weights.values()).union(max(x.upper() for x in tile_weights.values())))],
            "input_flat_floor": str(tile_floor), "input_flat_floor_decimal": float(tile_floor),
            "ground_probability": enclosed(tile_numerators[mu]/payloads),
            "flattened_ground_probability_before_herald": float(tile_floor*counts[mu]/payloads),
            "flattened_herald_nonzero_through_cap": float(tile_floor*through/payloads),
            "flattened_ground_probability_given_herald": str(Fraction(counts[mu], through)),
        },
        "certified_unique_babai_ground_probability": str(Fraction(counts[mu],payloads)),
        "shells": [{"q": q, "count": counts[q], "sum_conditional_pilot_probabilities": enclosed(numerators[q]),
                    "unconditional_joint_probability": enclosed(numerators[q]/payloads),
                    "orthogonal_tile_joint_probability": enclosed(tile_numerators[q]/payloads)}
                   for q in range(cap+1)],
        "minimum": mu, "minimum_support_sizes_even_odd": sorted(supports[mu]),
        "unnormalized_ground_pilot_sum": enclosed(numerators[mu]),
        "ground_probability": enclosed(ground),
        "ground_probability_without_conditional_line": enclosed(ground/p),
        "known_flat_floor": str(floor), "known_flat_floor_decimal": float(floor),
        "flattened_ground_probability_before_herald": float(flat_ground),
        "flattened_nonzero_through_cap_herald_probability": float(floor*through/payloads),
        "flattened_ground_probability_given_nonzero_through_cap": str(Fraction(counts[mu], through)),
    }


def outside_unique_radius():
    """Same pilot and nearest-plane rules on the previously studied p=113 case."""
    n, p, omega = 8, 113, 35
    weights = tuple(pow(omega, i, p) for i in range(n))
    assert pow(omega, n, p) == p-1
    cap = energy(kernel_incumbent(p, weights))
    even, odd = weights[::2], weights[1::2]
    m = len(even)
    _, _, basis, gs = eraser(p, even, cube_radius(p, m))
    width, stars = tile_data(basis, gs, p)
    assert width**2 > 4*cap*max(dot(v, v) for v in stars)
    primal_gs_min, babai = primal_decoder(basis, even, p)
    assert primal_gs_min < 4*cap
    count = payload_count(m, cap)
    # Execute the canonical map on every payload before the audit chooses mu.
    decoded = {}
    for i in range(count):
        y = payload_unrank(i, m, cap)
        decoded[y] = babai(-dot(y, odd) % p)

    ctx.prec = 160
    visits = 0
    shells = defaultdict(list)
    for f in integer_ball(n, cap):
        visits += 1
        if any(f) and dot(f, weights) % p == 0:
            shells[energy(f)].append((f[::2], f[1::2]))
    mu = min(shells)
    ground = shells[mu]
    missed = [(z, y) for z, y in ground if decoded[y] != z]
    assert len(ground) == 32 and len(missed) == 4
    def probability(pairs):
        return sum((orthogonal_tile_probability(z, stars, width) for z, _ in pairs),
                   start=arb(0)) / count
    uncovered = probability(missed)
    assert uncovered > 0
    wrong_energies = Counter(energy(decoded[y])+energy(y) for _,y in missed)
    return {"input": [n, p, omega], "input_lll_cap": cap, "grid_width": width,
            "primal_min_gs_squared": str(primal_gs_min), "uniqueness_threshold": 4*cap,
            "payloads_prepared": count, "posthoc_physical_ball_visits": visits,
            "minimum": mu, "minimizers": len(ground), "distinct_minimizer_payloads": len({y for _,y in ground}),
            "nearest_plane_minimizers": len(ground)-len(missed), "nearest_plane_misses": len(missed),
            "nearest_plane_energy_on_missed_payloads": dict(wrong_energies),
            "nearest_plane_ground_probability": str(Fraction(len(ground)-len(missed), count)),
            "tile_ground_preherald_probability": enclosed(probability(ground)),
            "tile_preherald_probability_on_misses": enclosed(uncovered)}


def adaptive_metric_grid():
    """Two conditional DFTs on t+Z^2 in the metric [[2,1],[1,3]]."""
    width, cap = 12, 5
    # Riesz representatives of the coordinate covectors are G^-1 e_j;
    # Gram-Schmidt gives beta=(v0,v1+v0/3), squared lengths (3/5,1/3).
    metric = Matrix([[2,1],[1,3]])
    dual_gram = metric.inv()
    mu10 = Fraction(dual_gram[0,1]/dual_gram[0,0])
    norms = (Fraction(dual_gram[0,0]), Fraction(dual_gram.det()/dual_gram[0,0]))
    assert mu10 == -Fraction(1,3) and width % mu10.denominator == 0
    tilt = (Fraction(1,7), Fraction(2,7))
    k = np.arange(width)

    def one_register(offset, forecast, radius):
        # Normalize the geometrically tilted input, impose the actual prefix
        # phase, and perform the negative Fourier transform.
        coeff = float(radius)**k
        norm = float(np.linalg.norm(coeff))
        vector = coeff * np.exp(2j*np.pi*k*float(forecast-offset)/width) / norm
        return np.fft.fft(vector, norm="ortho")

    def formula(value, radius):
        z = float(radius)*np.exp(-2j*np.pi*float(value % width)/width)
        normalizer = sqrt(width*sum(float(radius)**(2*j) for j in range(width)))
        if value % width == 0 and radius == 1:
            return width/normalizer
        return (1-z**width)/((1-z)*normalizer)

    def lift(label, offset):
        # Recover the centered physical reading, independently of its forecast.
        return label - width*((label+offset+Fraction(width,2))//width)

    cosets = list(product((Fraction(0), Fraction(1,3), Fraction(2,3)), repeat=2))
    cosets.append((Fraction(1,2), Fraction(1,2)))
    amp_error, norm_error = 0.0, 0.0
    tested_affordable, recoveries, prefix_normalizers = 0, 0, 0
    for coset in cosets:
        # Both the uniform and nonuniform versions use the same nonzero
        # displacement and second-coordinate forecast.
        for radius in (Fraction(1), Fraction(17,16)):
            first = one_register(coset[0], tilt[0], radius)
            norm_error = max(norm_error, abs(float(np.vdot(first, first).real)-1))
            prefix_normalizers += 1
            joint = {}
            forecasts = set()
            for i in range(width):
                x0 = lift(i, coset[0])
                beta0 = x0+coset[0]
                offset = coset[1]-mu10*beta0
                forecast = tilt[1]-mu10*tilt[0]+(beta0-tilt[0])/5
                forecasts.add(forecast)
                second = one_register(offset, forecast, radius)
                norm_error = max(norm_error, abs(float(np.vdot(second,second).real)-1))
                prefix_normalizers += 1
                for j in range(width):
                    x1 = lift(j, offset)
                    beta1 = x1+offset
                    actual = first[i]*second[j]
                    exact = formula(beta0-tilt[0], radius)*formula(beta1-forecast, radius)
                    amp_error = max(amp_error, abs(actual-exact))
                    key = (x0,x1)
                    assert key not in joint and (x0%width,x1%width) == (i,j)
                    physical = (x0+coset[0],x1+coset[1])
                    assert physical[1] == beta1+mu10*beta0
                    v0,v1 = physical
                    q = 2*v0*v0+2*v0*v1+3*v1*v1
                    assert q == beta0**2/norms[0]+beta1**2/norms[1]
                    joint[key] = abs(actual)**2
                    recoveries += 1
            assert len(forecasts) == width and len(joint) == width**2
            norm_error = max(norm_error, abs(sum(joint.values())-1))
            # |v_i|^2 <= cap*(G^-1)_ii <=3 on the tested ball.
            for x0,x1 in product(range(-3,4),repeat=2):
                v0,v1 = x0+coset[0],x1+coset[1]
                if 2*v0*v0+2*v0*v1+3*v1*v1 <= cap:
                    assert (x0,x1) in joint
                    tested_affordable += 1
    assert max(amp_error,norm_error) < 2e-14
    return {"gram":[[int(x) for x in row] for row in metric.tolist()], "grid_width":width,
            "cosets":len(cosets), "nonzero_phase_tilt":list(map(str,tilt)),
            "geometric_ratios":["1","17/16"], "distinct_conditional_forecasts_per_coset":width,
            "prefix_normalizers":prefix_normalizers, "rank_inverse_checks":recoveries,
            "affordable_recoveries_through_5":tested_affordable,
            "max_complex_amplitude_error":float(amp_error), "max_squared_norm_error":norm_error}


if __name__ == "__main__":
    print(json.dumps({"tiny_grid": small_grid(), "tiny_orthogonal_tile": small_tile(), "native": native_replay(),
                      "p113_outside_unique_radius": outside_unique_radius(), "adaptive_spd_grid": adaptive_metric_grid()}, indent=2))
