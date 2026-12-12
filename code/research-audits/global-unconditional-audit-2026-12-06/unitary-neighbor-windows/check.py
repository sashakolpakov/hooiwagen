#!/usr/bin/env python3
"""Exact descriptor/count audit; never expands the large residue set."""
import hashlib
import json
import math
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]

def centered(a, p):
    return (a + (p - 1) // 2) % p - (p - 1) // 2

def rank(s, p, t):
    value = (s * t + (p - 1) // 2) // p
    return value if s > 0 else -value

def select(s, p, k):
    assert 1 <= k <= abs(s)
    h = (p - 1) // 2
    if s > 0:
        return (k * p - h + s - 1) // s
    return (h + (k - 1) * p) // (-s) + 1

def check_prime(p):
    assert p > 2 and p % 2
    divisions = 0
    for d in range(3, math.isqrt(p) + 1, 2):
        divisions += 1
        assert p % d, (p, d)
    return divisions

def descriptors(n, p, r, multiplier):
    rows = []
    sampled_checks = 0
    for j in range(n):
        s = centered(multiplier * pow(r, j, p), p)
        kmax = abs(s)
        assert kmax and rank(s, p, 0) == 0 and rank(s, p, p - 1) == kmax
        samples = []
        for k in sorted({1, 2, 3, kmax // 2, kmax - 2, kmax - 1, kmax}):
            if 1 <= k <= kmax:
                t = select(s, p, k)
                assert 1 <= t <= p - 1
                assert rank(s, p, t) == k and rank(s, p, t - 1) == k - 1
                samples.append([k, t])
                sampled_checks += 1
        rows.append({"j": j, "signed_slope": s, "wrap_events": kmax,
                     "rank_select_samples": samples})
    return {"multiplier": multiplier, "descriptors": rows,
            "coordinate_events": sum(row["wrap_events"] for row in rows),
            "max_coordinate_events": max(row["wrap_events"] for row in rows),
            "minimum_fixed_floor_intervals": 1 + max(row["wrap_events"] for row in rows),
            "rank_select_checks": sampled_checks}

def orbit_bounds(n, p, B):
    assert (p - 1) % (2 * n) == 0 and B >= 2
    count = (p - 1) // (2 * n)
    baseline_sum = (p * p - 1) // 24
    assert (p * p - 1) % 24 == 0
    limit = p * (B - 1)
    excluded_upper = min(count, baseline_sum // (limit + 1))
    return {"nonzero_scalar_orbits": count,
            "sum_orbit_baseline_scaled_energy": baseline_sum,
            "affordable_baseline_scaled_limit": limit,
            "excluded_orbits_upper_bound": excluded_upper,
            "distinct_raw_responses_through_degree_p_minus_1_lower_bound": count - excluded_upper,
            "mean_baseline_energy_numerator": n * (p + 1),
            "mean_baseline_energy_denominator": 12 * p}

def tiny_control(n, p, r):
    assert pow(r, n, p) == p - 1
    multiplier = pow(n, -1, p)
    event_checks = 0
    for mult in (multiplier, 1):
        for j in range(n):
            s = centered(mult * pow(r, j, p), p)
            floors = [(s * t + (p - 1) // 2) // p for t in range(p)]
            events = [t for t in range(1, p) if floors[t] != floors[t - 1]]
            assert len(events) == abs(s)
            assert events == [select(s, p, k) for k in range(1, abs(s) + 1)]
            for t in range(p):
                assert s * t - p * floors[t] == centered(s * t, p)
                assert rank(s, p, t) == sum(e <= t for e in events)
                event_checks += 1
    seen, absolute_seen, firsts = set(), set(), set()
    baselines = []
    for t in range(1, p):
        if t in seen:
            continue
        orbit = {t * pow(r, k, p) % p for k in range(2 * n)}
        assert len(orbit) == 2 * n and not (seen & orbit)
        seen |= orbit
        aa = [centered(t * multiplier * pow(r, j, p), p) for j in range(n)]
        absset = set(map(abs, aa))
        assert len(absset) == n and not (absolute_seen & absset)
        absolute_seen |= absset
        numerator = sum(a * a for a in aa)
        assert numerator % p == 0
        baselines.append(numerator // p)
        first = p - 2 * max(absset)
        assert first not in firsts
        firsts.add(first)
        costs = [p * u * u + 2 * a * u for a in aa for u in (-2, -1, 1, 2)]
        assert min(costs) == first and costs.count(first) == 1
    assert seen == set(range(1, p))
    assert absolute_seen == set(range(1, (p + 1) // 2))
    bounds = orbit_bounds(n, p, 2)
    assert sum(baselines) == bounds["sum_orbit_baseline_scaled_energy"]
    affordable = sum(k <= p for k in baselines)
    assert affordable >= bounds["distinct_raw_responses_through_degree_p_minus_1_lower_bound"]
    return {"n": n, "p": p, "r": r, "status": "PASS", "event_formula_checks": event_checks,
            "orbits": len(baselines), "baseline_scaled_values": baselines,
            "distinct_first_positive_cost_exponents": sorted(firsts),
            "B2_affordable_orbits": affordable, "B2_bounds": bounds}

def main():
    start = time.perf_counter()
    freeze = json.loads((HERE / "freeze.json").read_text())
    for name, digest in freeze["sha256"].items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    controls = [tiny_control(*triple) for triple in
                ((2, 5, 2), (2, 13, 5), (2, 17, 4), (4, 41, 3))]
    n, p, r, B = 128, 4294968833, 3579871529, 16
    divisions = check_prime(p)
    assert n >= 2 and n & (n - 1) == 0 and pow(r, n, p) == p - 1
    original = descriptors(n, p, r, pow(n, -1, p))
    reparameterized = descriptors(n, p, r, 1)
    result = {"status": "PASS", "input": {"n": n, "p": p, "r": r, "B": B},
              "trial_prime_divisions": divisions, "controls": controls,
              "original_parameterization": original,
              "bijective_reparameterization": reparameterized,
              "orbit_bounds": orbit_bounds(n, p, B),
              "large_residues_enumerated": 0, "large_scalar_orbits_enumerated": 0,
              "large_wrap_event_lists_expanded": 0, "theta_coefficients_computed": 0,
              "elapsed_seconds": time.perf_counter() - start,
              "scope": "Succinct descriptor and explicit-response cost assessment; no lower bound on arbitrary theta aggregation.",
              "freeze_sha256": hashlib.sha256((HERE / "freeze.json").read_bytes()).hexdigest()}
    (HERE / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ("status", "input", "orbit_bounds", "elapsed_seconds")}, indent=2))
    print("original minimum intervals:", original["minimum_fixed_floor_intervals"])
    print("reparameterized minimum intervals:", reparameterized["minimum_fixed_floor_intervals"])

if __name__ == "__main__":
    main()
