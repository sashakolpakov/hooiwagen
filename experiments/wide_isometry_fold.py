"""Exact finite replay of wide ramified isometry folds, down to degree >=2.

For n=m*d and I=pi_n^e R_n, the actual fixed child is
pi_m^ceil(e/d) R_m. Membership for e<=n is tested by the full binary jet,
not just the coefficient-sum parity. The metric must descend to R_m.
The finite enumerations below prove only their explicit fixtures; the general
ideal classification and extraction argument are mathematical results.
"""
import json
import time
from fractions import Fraction
from math import isqrt, lcm

from ramified_block_transfer import LocalOption, ramified_divides, solve as transfer_solve
from row_comparison_search import integer_ball, inverse, mul, mv
from sunit_probe import determinant, multiplication_matrix


def norm(x):
    return sum(z * z for z in x)


def shift(x, power):
    n = len(x)
    out = [0] * n
    for j, z in enumerate(x):
        exponent = (j + power) % (2 * n)
        out[exponent % n] += (-1 if exponent >= n else 1) * z
    return tuple(out)


def member(x, e):
    """pi_n^e membership for 0<=e<=n, since pi_n^n R_n=2R_n."""
    n = len(x)
    if n < 2 or n & (n - 1) or not 0 <= e <= n:
        raise ValueError("dyadic n>=2 and 0<=e<=n required")
    bits = sum((z & 1) << i for i, z in enumerate(x))
    # Lucas: (1+X)^e has coefficient one at precisely the submasks of e.
    modulus = sum(1 << i for i in range(e + 1) if i & e == i)
    while bits and bits.bit_length() > e:
        bits ^= modulus << (bits.bit_length() - e - 1)
    return bits == 0


def blocks(x, m):
    d = len(x) // m
    return tuple(tuple(x[i + d * j] for j in range(m)) for i in range(d))


def embed(x, n, block=0):
    d = n // len(x)
    out = [0] * n
    for j, z in enumerate(x):
        out[block + d * j] = z
    return tuple(out)


def energy(x, lag=None):
    if lag is None:
        return norm(x)
    tx = shift(x, lag)
    value = 3 * norm(x) + 2 * sum(a * b for a, b in zip(x, tx))
    # An exact positive row certificate, also justifying the oracle's ball.
    assert value == norm(x) + norm(tuple(a + b for a, b in zip(x, tx)))
    return value


def fold(x, e, m, weighted=False):
    """Return an actual nonzero child of no greater inherited energy."""
    n = len(x)
    if m < 2 or m & (m - 1) or n % m or m >= n or not any(x) or not member(x, e):
        raise ValueError("a nonzero feasible parent and a proper Gaussian-or-higher child required")
    d, child_e = n // m, (e + n // m - 1) // (n // m)
    parts = blocks(x, m)
    child_q = lambda a: energy(a, 1 if weighted else None)
    assert energy(x, d if weighted else None) == sum(map(child_q, parts))
    assert all(member(a, e // d) for a in parts)
    direct = [a for a in parts if any(a) and member(a, child_e)]
    if direct:
        y, kind = min(direct, key=child_q), "direct"
    else:
        # A one-block parent would satisfy exactly the child membership rule.
        active = [a for a in parts if any(a)]
        assert e % d and len(active) >= 2
        a = min(active, key=child_q)
        ia = shift(a, m // 2)
        y = tuple(u - v for u, v in zip(a, ia))
        assert child_q(y) == 2 * child_q(a)
        kind = "quarter_turn"
    assert any(y) and member(y, child_e)
    assert child_q(y) <= energy(x, d if weighted else None)
    assert member(embed(y, n), e)
    return y, kind


def exact_oracle(n, e, bound, lag=None):
    """Complete actual integer ball, using q>=coefficient norm squared."""
    best, minima, tested = None, [], 0
    for x in integer_ball(n, bound):
        tested += 1
        if not any(x) or not member(x, e):
            continue
        value = energy(x, lag)
        if value > bound:
            continue
        if best is None or value < best:
            best, minima = value, [x]
        elif value == best:
            minima.append(x)
    if best is None:
        raise AssertionError("the supplied oracle cap has no witness")
    return best, minima, tested


def odd_glue_fixture():
    """An actual odd-index prime constraint, not a ramified approximation."""
    n, p, omega, m = 128, 257, 3, 2
    d = n // m
    assert pow(omega, n, p) == p - 1 and pow(omega, 2 * n, p) == 1
    theta = pow(omega, d, p)
    assert theta * theta % p == p - 1
    powers = [pow(omega, i, p) for i in range(n)]
    syndrome = lambda x: sum(a * b for a, b in zip(x, powers)) % p
    # No norm-one word vanishes. A norm-two word would identify distinct
    # signed powers among the first n positions, contrary to order 2n.
    assert len({v for a in powers for v in (a, -a % p)}) == 2 * n
    k = next(k for k in range(2 * n) if pow(omega, k, p) == 4)
    shortest = [0] * n
    shortest[0], shortest[1] = 1, 1
    shortest[k % n] -= 1 if k < n else -1
    assert norm(shortest) == 3 and syndrome(shortest) == 0
    # In a pure Gaussian block, p divides a^2+b^2 for every nonzero
    # kernel word. The following actual norm-p witness proves that minimum.
    gaussian = min((a, b) for a in range(-16, 17) for b in range(-16, 17)
                   if a * a + b * b == p and (a + theta * b) % p == 0)
    assert syndrome(embed(gaussian, n)) == 0
    residue = -sum(powers[:d - 1]) * pow(powers[d - 1], -1, p) % p
    c = (residue + p // 2) % p - p // 2
    assert c != 0
    seed = [0] * n
    seed[:d] = [1] * (d - 1) + [c]
    assert syndrome(seed) == 0 and sum(any(a) for a in blocks(seed, m)) == d
    # Among 512 subsets of the nine lightest (1+i)-scaled blocks, retain
    # the cheapest actual equal-residue pair. Their difference is feasible.
    labels = [(1 + theta) * powers[i] % p for i in range(9)]
    buckets, collision, best_support = {}, None, 10
    for mask in range(1 << 9):
        label = sum(labels[i] for i in range(9) if mask >> i & 1) % p
        for previous in buckets.get(label, ()):
            support = (mask ^ previous).bit_count()
            if support < best_support:
                collision, best_support = (previous, mask), support
        buckets.setdefault(label, []).append(mask)
    assert collision is not None and best_support > 0
    left, right = collision
    improvement = [0] * n
    for i in range(9):
        value = (left >> i & 1) - (right >> i & 1)
        improvement[i] = improvement[i + d] = value
    assert syndrome(improvement) == 0 and norm(improvement) == 2 * best_support
    assert norm(improvement) < norm(seed)
    assert 2 ** 11 <= p * 12 and 2 ** 12 > p * 13
    assert 2 ** 9 <= 2 * p < 2 ** 10
    return {"degree": n, "prime": p, "root": omega, "root_order": 2 * n,
            "child_degree": m, "theta": theta, "index_in_R": p,
            "parent_minimum": 3, "parent_witness_nonzeros":
                [(i, z) for i, z in enumerate(shortest) if z],
            "pure_axis_minimum": p, "gaussian_witness": gaussian,
            "support_bound_from_2t_le_p_t1": 11,
            "support_bound_at_e0_from_2t_le_2p": 9,
            "seed_last_coefficient": c, "seed_energy": norm(seed),
            "seed_active_blocks": d, "subset_masks": collision,
            "subset_labels_tested": 1 << 9, "collision_syndrome":
                sum(labels[i] for i in range(9) if left >> i & 1) % p,
            "improvement_energy": norm(improvement), "improvement_blocks": best_support,
            "improvement_nonzeros": [(i, z) for i, z in enumerate(improvement) if z]}


def joint_transfer_fixture(m, e, p, omega, basis, kappa, a_valuation, weighted, witness):
    """Original native residue AND positive ramified jet, in an actual A basis."""
    n = len(witness)
    d = n // m
    bound = energy(witness, d if weighted else None)
    assert n == 8 and 0 < e < d and all(p % a for a in range(2, isqrt(p) + 1))
    assert pow(omega, n, p) == p - 1
    powers = tuple(pow(omega, i, p) for i in range(n))
    syndrome = lambda x: sum(a * b for a, b in zip(x, powers)) % p
    parent_e = d * a_valuation + e
    assert any(witness) and member(witness, parent_e) and syndrome(witness) == 0
    binv = inverse(basis)
    denominator = lcm(*(z.denominator for row in binv for z in row))
    integer_inverse = [[int(z * denominator) for z in row] for row in binv]

    def coordinates(a):
        values = mv(integer_inverse, a)
        return None if any(z % denominator for z in values) else tuple(z // denominator for z in values)

    columns = tuple(zip(*basis))
    assert abs(determinant(basis)) == 2 ** a_valuation
    assert all(member(a, a_valuation) for a in columns)
    assert any(z & 1 for z in kappa)
    for a in columns:
        pi_a = tuple(u - v for u, v in zip(a, shift(a, 1)))
        z = coordinates(pi_a)
        assert z is not None and sum(u * v for u, v in zip(kappa, z)) % 2 == 0
    # The bit kernel therefore equals pi_F*A: inclusion and index are both two.
    generator = embed(columns[0], n)
    pi_n = (1, -1) + (0,) * (n - 2)
    for _ in range(e):
        generator = mul(generator, pi_n)
    assert member(generator, parent_e) and syndrome(generator) != 0
    # The native map on E is surjective, so its actual odd quotient has order p.
    q = lambda a: energy(a, 1 if weighted else None)
    tables = [[] for _ in range(d)]
    local_physical = 0
    for a in integer_ball(m, bound):
        z = coordinates(a)
        if z is None or q(a) > bound:
            continue
        assert mv(basis, z) == a and member(a, a_valuation)
        k = sum(u * v for u, v in zip(kappa, z))
        assert member(a, a_valuation + 1) == (k % 2 == 0)
        local_physical += 1
        for i in range(d):
            value = sum(a[j] * powers[i + d * j] for j in range(m))
            # ell = sigma_int + p*kappa_total/2 is integral on E, but
            # generally not on D. Its doubled extension has modulus 2p.
            label = (2 * value + p * k) % (2 * p)
            tables[i].append(LocalOption(k & 1, (label,), any(a), q(a), z))
    assert any(o.syndrome[0] & 1 for table in tables for o in table)
    got = transfer_solve(tables, (e,), (2 * p,))
    assert got is not None
    parts = tuple(mv(basis, option.payload) for option in got.witness)
    recovered = tuple(parts[i % d][i // d] for i in range(n))
    assert member(recovered, parent_e) and syndrome(recovered) == 0 and any(recovered)
    assert energy(recovered, d if weighted else None) == got.cost
    total_kappa = sum(sum(u * v for u, v in zip(kappa, opt.payload)) for opt in got.witness)
    assert total_kappa % 2 == 0
    lifted = sum(a * b for a, b in zip(recovered, powers)) + p * (total_kappa // 2)
    assert lifted % p == 0
    # Independent original-coordinate oracle: no transfer feasible() helper,
    # no abstract parity shortcut, and all possible improvements are included.
    best, checked = None, 0
    for x in integer_ball(n, bound):
        checked += 1
        if not any(x) or not member(x, parent_e) or syndrome(x):
            continue
        abstract = tuple(coordinates(a) for a in blocks(x, m))
        assert all(a is not None for a in abstract)
        ks = [sum(u * v for u, v in zip(kappa, a)) for a in abstract]
        assert ramified_divides(sum((k & 1) << i for i, k in enumerate(ks)), e)
        assert (2 * sum(a * b for a, b in zip(x, powers)) + p * sum(ks)) % (2 * p) == 0
        value = energy(x, d if weighted else None)
        best = value if best is None else min(best, value)
    assert best == got.cost
    no_jet = transfer_solve(tables, (0,), (2 * p,))
    no_residue = transfer_solve([[LocalOption(o.bits, (), o.nonzero, o.cost, o.payload)
                                 for o in table] for table in tables], (e,))
    assert no_jet is not None and no_residue is not None
    gram = [[Fraction(q(tuple(a + b for a, b in zip(x, y))) - q(x) - q(y), 2)
             for y in columns] for x in columns]
    assert all(z.denominator == 1 for row in gram for z in row)
    return {"degree": n, "child_degree": m, "block_count": d, "jet_exponent": e,
            "A_ramified_valuation": a_valuation, "original_ramified_exponent": parent_e,
            "odd_index": p, "root": omega, "extended_syndrome_modulus": 2 * p,
            "genuinely_half_integral_extension_on_D": True,
            "A_basis": basis, "actual_child_gram": [[int(z) for z in row] for row in gram],
            "quotient_bit_on_A_coordinates": [z & 1 for z in kappa],
            "local_options_per_block": local_physical, "minimum": int(got.cost),
            "minimum_without_jet": int(no_jet.cost), "minimum_without_residue": int(no_residue.cost),
            "original_coordinate_witness": recovered, "backtracked_A_coordinates":
                [opt.payload for opt in got.witness], "complete_ball_points": checked,
            "pair_checks": got.stats["pair_checks"], "peak_states": got.stats["peak_states"]}


def replay():
    started = time.monotonic()
    cache = {n: tuple(integer_ball(n, 2)) for n in (2, 4, 8, 16, 32)}
    counts = {"uniform_exponents": 0, "wide_edges": 0, "extractions": 0,
              "direct": 0, "quarter_turn": 0, "pure_membership_checks": 0}
    uniform = []
    for n in (4, 8, 16, 32):
        pi = (1, -1) + (0,) * (n - 2)
        assert abs(determinant(multiplication_matrix(pi))) == 2
        for e in range(n // 2):
            feasible = [x for x in cache[n] if any(x) and member(x, e)]
            minimum = min(map(norm, feasible))
            assert minimum == (1 if e == 0 else 2)
            counts["uniform_exponents"] += 1
            for m in (a for a in cache if 2 <= a < n and n % a == 0):
                d, child_e = n // m, (e + n // m - 1) // (n // m)
                child_min = min(norm(x) for x in cache[m] if any(x) and member(x, child_e))
                assert child_min == minimum
                counts["wide_edges"] += 1
                # Test EVERY pure block position, including its glued exclusion.
                for y in cache[m]:
                    for i in range(d):
                        assert member(embed(y, n, i), e) == member(y, child_e)
                        counts["pure_membership_checks"] += 1
                for x in feasible:
                    _, kind = fold(x, e, m)
                    counts["extractions"] += 1
                    counts[kind] += 1
            uniform.append({"degree": n, "exponent": e, "minimum": minimum,
                            "minima_in_complete_ball": sum(norm(x) == minimum for x in feasible)})
    assert counts["quarter_turn"] > 0
    # A genuine fourfold jump with a metric invariant over R_4, but not Q(i).
    n, m, e = 16, 4, 1
    d = n // m
    trace_checks = 0
    for i in range(n):
        for j in range(i, n):
            x = tuple(int(k == i) + int(k == j) for k in range(n))
            assert energy(x, d) == sum(energy(a, 1) for a in blocks(x, m))
            trace_checks += 1
    witness = (1, -1, 0, 0)
    assert member(witness, 1) and energy(witness, 1) == 4
    child_min, child_vectors, child_tested = exact_oracle(m, 1, 4, lag=1)
    parent_min, parent_vectors, parent_tested = exact_oracle(n, e, 4, lag=d)
    assert parent_min == child_min == 4
    for x in parent_vectors:
        y, _ = fold(x, e, m, weighted=True)
        assert energy(y, 1) == child_min
    # beta=3+eta+eta^-1; tau(eta)=-eta. Their ideals are distinct:
    # beta*tau(beta)=7, beta+tau(beta)=6, and beta is a nonunit.
    beta = tuple(3 if j == 0 else 1 if j == d else -1 if j == n - d else 0
                 for j in range(n))
    conjugate = tuple(6 * int(j == 0) - beta[j] for j in range(n))
    assert mul(beta, conjugate) == (7,) + (0,) * (n - 1)
    beta_norm = abs(determinant(multiplication_matrix(beta)))
    assert beta_norm == 7 ** (n // 2)
    # The pi_n^(2e) polarization factor is Galois invariant. It cannot repair
    # this noninvariance, so the original metric has no full isometry chain.
    gram_det = beta_norm * 2 ** (2 * e)
    partial = {"degree": n, "child_degree": m, "jump": d, "exponent": e,
               "child_exponent": 1, "parent_minimum": parent_min,
               "child_minimum": child_min, "parent_minima": len(parent_vectors),
               "child_minima": len(child_vectors), "parent_ball_points": parent_tested,
               "child_ball_points": child_tested, "gram_determinant": gram_det,
               "complete_gram_trace_checks": trace_checks,
               "polarization_galois_invariant": False,
               "noninvariance_certificate": "beta*tau(beta)=7, beta+tau(beta)=6, |N(beta)|>1"}
    try:
        fold((1, 0, 0, 0), 1, 2)
        raise AssertionError("accepted an infeasible parent")
    except ValueError:
        pass
    odd_glue = odd_glue_fixture()
    first = joint_transfer_fixture(
        4, 1, 17, 3, [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        (1, 2, 1, 1), 0, True, (-1, 0, 0, -1, 0, 1, 0, -1))
    base = (-2, 0, -1, -1, -1, -1, 0, 0)
    second_witness = tuple(a + b for a, b in zip(base, shift(base, 4)))
    second = joint_transfer_fixture(2, 3, 97, 8, [[1, 0], [1, 2]], (1, 2),
                                    1, False, second_witness)
    assert second["minimum_without_jet"] < second["minimum"]
    return {"status": "PASS", "counts": counts, "uniform_cases": uniform,
            "partial_jump": partial, "odd_glue": odd_glue,
            "joint_metric_jet_residue": [first, second],
            "runtime_seconds": round(time.monotonic() - started, 3),
            "scope": "Exact finite ramified membership/fold checks; no unrestricted fold constructor."}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
