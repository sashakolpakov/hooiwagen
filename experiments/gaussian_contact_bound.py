#!/usr/bin/env python3
"""Certified transfer bound for simultaneous Gaussian correlation contacts.

Run: python3 experiments/gaussian_contact_bound.py
Requires python-flint. Arb encloses every finite matrix operation; a separate
rational Gaussian tail bounds the omitted infinite matrix. No native-prime
distribution of shortest words over the native primes is assumed.

For U a Gaussian shift with cycle length L and twist +/-i, one contact-sign
branch has q((U-(1+i)I)f)=q(f)+2. Its generating matrix is
 T[z,w]=(4/5)^(|z|^2+|w|^2) (1/5)^|w-(1+i)z|^2.
Other contact signs differ by Gaussian unit changes. For L=4 we certify the
twisted trace. For L>=8, L is divisible by four and Schatten Holder gives
 |Tr(V T^L)| <= ||T^4||_HS^(L/4).
Radius nine certifies a common bound of 1.22611 and rate <.24849 for
q(f)<=.067310n and filtered energy <=q(f)+n/192.

The final independent four-coordinate enumeration proves why L=2 must be
excluded: explicit contact words already have exponential rate >1/4.
A finite degree-eight check separately tries closed rotational digit paths.
"""

import argparse
import itertools
import json
import time

from flint import arb, arb_mat, ctx, fmpq, fmpq_poly

from skew_product_windows import ball, evaluate


def powers(base, maximum):
    values = [arb(1)]
    for _ in range(maximum):
        values.append(values[-1] * base)
    return values


def gaussian_tail(radius):
    """Exact rational upper bounds on Z and its omitted square-box mass.

    With q=16/25, theta=sum_{a in Z} q^(a^2). The positive tail after R
    is <=2 q^((R+1)^2)/(1-q^(2R+3)); hence Z=theta^2 and
    Zout <= (theta_R+tail)^2-theta_R^2.
    """
    q = fmpq(16, 25)
    theta_r = 1 + 2 * sum((q ** (a * a) for a in range(1, radius + 1)), fmpq(0))
    tail = 2 * q ** ((radius + 1) ** 2) / (1 - q ** (2 * radius + 3))
    z_upper = (theta_r + tail) ** 2
    z_out_upper = z_upper - theta_r**2
    assert z_upper < 10
    eta = arb(2 * z_upper * z_out_upper).sqrt()
    # ||T||_HS, ||T_R||_HS <= Z. Expanding the fourth-power difference,
    # each term has HS and nuclear norm <= eta Z^3. Thus this bounds
    # both norms, and in particular every unitary-twisted trace error.
    fourth_error = 4 * eta * arb(z_upper) ** 3
    return z_upper, z_out_upper, eta, fourth_error


def transfer_certificate(radius):
    points = list(itertools.product(range(-radius, radius + 1), repeat=2))
    index = {z: i for i, z in enumerate(points)}
    norms = [x * x + y * y for x, y in points]
    alpha = powers(arb(4) / 5, 4 * radius * radius)
    beta = powers(arb(1) / 5, 18 * radius * radius)
    rows = []
    for (x, y), nz in zip(points, norms):
        row = []
        for (u, v), nw in zip(points, norms):
            defect = (u - x + y) ** 2 + (v - x - y) ** 2
            row.append(alpha[nz + nw] * beta[defect])
        rows.append(row)
    matrix = arb_mat(rows)
    square = matrix * matrix
    fourth = square * square
    size = len(points)
    hs_finite = sum(
        (fourth[i, j] ** 2 for i in range(size) for j in range(size)), arb(0)
    ).sqrt()
    traces = {}
    for sign in (1, -1):
        traces[sign] = sum(
            (fourth[i, index[(-sign * y, sign * x)]]
             for i, (x, y) in enumerate(points)), arb(0)
        )

    z_upper, z_out_upper, eta, error = gaussian_tail(radius)
    hs_upper = hs_finite + error
    trace_upper = {sign: value + error for sign, value in traces.items()}
    if radius >= 9:
        common_bound = fmpq(122611, 100000)
        gap_denominator = 192
        rate_bound = fmpq(24849, 100000)
    else:
        # The smaller truncation retains its earlier, weaker certificate.
        common_bound = fmpq(127, 100)
        gap_denominator = 512
        rate_bound = fmpq(24727, 100000)
    assert hs_upper < arb(common_bound)
    assert all(value < arb(common_bound) for value in trace_upper.values())

    log_two = arb(2).log()
    b = arb(fmpq(6731, 100000))
    prefactor = b * arb(fmpq(125, 16)).log() / log_two
    contact_rate = prefactor + arb(common_bound).log() / (8 * log_two)
    rate = contact_rate + arb(5).log() / (gap_denominator * log_two)
    assert rate < arb(rate_bound) < arb(fmpq(1, 4))
    return {
        "radius": radius,
        "matrix_size": size,
        "Z_upper": str(arb(z_upper)),
        "Zout_upper": str(arb(z_out_upper)),
        "T_tail_HS_upper": str(eta),
        "fourth_power_nuclear_and_HS_error": str(error),
        "finite_T4_HS": str(hs_finite),
        "infinite_T4_HS_upper": str(hs_upper),
        "finite_L4_twisted_traces": {str(s): str(v) for s, v in traces.items()},
        "infinite_L4_trace_uppers": {str(s): str(v) for s, v in trace_upper.items()},
        "filtered_energy_gap_per_dimension": f"1/{gap_denominator}",
        "certified_common_bound": str(common_bound),
        "prefactor_rate_at_0.06731": str(prefactor),
        "rate_without_gap_upper": str(contact_rate),
        "total_rate_upper": str(rate),
    }


def short_cycle_obstruction():
    """Exact local enumeration, then a multinomial asymptotic lower bound."""
    types = {(1, 0): 0, (2, 1): 0, (3, 2): 0}
    for f in itertools.product((-1, 0, 1), repeat=4):
        energy = sum(a * a for a in f)
        shifted = (-f[3], f[0], f[1], f[2])
        shifted3 = (-f[1], -f[2], -f[3], f[0])
        lag = sum(a * b for a, b in zip(f, shifted))
        lag3 = sum(a * b for a, b in zip(f, shifted3))
        assert lag3 == -lag
        if (energy, lag) in types:
            types[energy, lag] += 1
            times_i = (-f[2], -f[3], f[0], f[1])
            defect = sum((u - a - ia) ** 2
                         for u, a, ia in zip(shifted, f, times_i))
            assert defect == 3 * energy - 4 * lag
    assert list(types.values()) == [8, 8, 8]

    # Among N=n/4 four-cycles choose K of each type and one extra unit.
    # Then B=6K+1, r_j=3K, r_(j+m)=-3K, and the transfer energy is B+2.
    # Taking K/n -> 1/96 gives B/n ->1/16<.06731. Its rate is
    # (27+log2(3)-7log2(7))/32 >1/4, proved by this integer inequality.
    assert 3 * 2**19 > 7**7
    log2 = arb(2).log()
    rate = (27 + arb(3).log() / log2 - 7 * arb(7).log() / log2) / 32
    assert rate > arb(fmpq(1, 4))
    b = arb(fmpq(6731, 100000))
    u, p0 = 2 * b / 3, 1 - 2 * b
    cap_rate = -(p0 * p0.log() + 3 * u * u.log()) / (4 * log2) + 3 * b / 2
    return {
        "local_type_counts_energy_lag": {str(k): v for k, v in types.items()},
        "global_energy_and_lags": "B=6K+1; r_j=3K; r_(j+m)=-3K",
        "energy_density_for_exact_lower_bound": "1/16",
        "lower_bound_rate_at_1_over_16": str(rate),
        "integer_proof_rate_exceeds_quarter": "3*2^19 > 7^7",
        "lower_bound_rate_at_0.06731": str(cap_rate),
    }


def closed_rotation_replay():
    """Try every g of energy five and f_1=X^j f, with no minimum supplied."""
    n, p, root, budget = 8, 17, 3, 3
    guides = [w for w, e in ball(n, budget + 2)
              if e == budget + 2 and evaluate(w, root, p) == 0]
    X = fmpq_poly([0, 1])
    modulus = X**n + 1
    step = 1 + X**(n // 2)
    words = set()
    passes = 0
    for j in range(2 * n):
        denominator = (1 - step * X**j) % modulus
        gcd, inverse, _ = denominator.xgcd(modulus)
        assert gcd == 1
        for guide in guides:
            candidate = inverse * fmpq_poly(list(guide)) % modulus
            if candidate.denom() != 1:
                continue
            word = tuple(int(candidate[i]) for i in range(n))
            if sum(a * a for a in word) != budget or evaluate(word, root, p):
                continue
            assert denominator * candidate % modulus == fmpq_poly(list(guide))
            words.add(word)
            passes += 1
    reference = {w for w, e in ball(n, budget) if e and evaluate(w, root, p) == 0}
    assert len(guides) == 112 and passes == 80 and words == reference and len(words) == 32
    return {
        "input_n_p_root": [n, p, root],
        "guides": len(guides),
        "exact_quotients_tested": 2 * n * len(guides),
        "physical_passes": passes,
        "distinct_minima": len(words),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=int, default=9)
    parser.add_argument("--precision", type=int, default=128)
    args = parser.parse_args()
    if args.radius < 1 or args.precision < 64:
        parser.error("radius must be positive and precision at least 64")
    ctx.prec = args.precision
    started = time.monotonic()
    result = {"precision_bits": args.precision}
    result["L_at_least_4_certificate"] = transfer_certificate(args.radius)
    result["L_equals_2_obstruction"] = short_cycle_obstruction()
    result["closed_rotational_paths"] = closed_rotation_replay()
    result["elapsed_seconds"] = round(time.monotonic() - started, 3)
    result["status"] = "PASS"
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
