#!/usr/bin/env python3
"""Exact syndrome Plotkin DP, with backtracking and independent small replays.

Row i is a binary polynomial divisible by (X+1)**exponents[i], of
power-of-two length n. Each position has a finite table indexed by
(row bits, finite-group syndrome, nonzero), with exact rational costs.
This solves the supplied finite local-cost problem; constructing those
tables for an arbitrary metric or controlling a growing syndrome group
is a separate obligation. Run this file to print its JSON self-test report.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isqrt, log2
import json
import random


@dataclass(frozen=True)
class LocalOption:
    bits: int
    syndrome: tuple[int, ...]
    nonzero: bool
    cost: Fraction
    payload: tuple[int, ...] = ()

    def __post_init__(self):
        if isinstance(self.cost, float):
            raise TypeError("Use integer or Fraction costs, not floating point")
        object.__setattr__(self, "cost", Fraction(self.cost))
        object.__setattr__(self, "syndrome", tuple(self.syndrome))
        object.__setattr__(self, "payload", tuple(self.payload))


@dataclass(frozen=True)
class Trace:
    site: int | None = None
    option: LocalOption | None = None
    left: Trace | None = None
    right: Trace | None = None


@dataclass(frozen=True)
class Entry:
    cost: Fraction
    trace: Trace


@dataclass
class Result:
    cost: Fraction
    witness: tuple[LocalOption, ...]
    stats: dict


def group_add(a, b, moduli):
    return tuple((x + y) % q for x, y, q in zip(a, b, moduli))


def _recover(trace, n):
    leaves = {}
    stack = [trace]
    while stack:
        node = stack.pop()
        if node.site is not None:
            assert node.option is not None and node.site not in leaves
            leaves[node.site] = node.option
        else:
            assert node.left is not None and node.right is not None
            stack.extend((node.left, node.right))
    assert len(leaves) == n
    return tuple(leaves[i] for i in range(n))


def solve(local_tables, exponents, moduli=(), target=None, require_nonzero=True):
    """Return the exact minimum and original local witnesses, or None.

    One fold replaces lower rows by a+b and upper rows by b, imposing
    a=b in the latter. Free lower-row b bits are eliminated locally.
    There are at most S=2**(r+1)*|G| states per site; this direct
    implementation performs O(n*S*S) table-pair checks and retains
    O(n*S) winning backpointers. Costs have exact Fraction arithmetic.
    """
    n, r = len(local_tables), len(exponents)
    moduli = tuple(moduli)
    if not n or n & (n - 1) or not r:
        raise ValueError("Require power-of-two length and at least one row")
    if any(not isinstance(q, int) or q < 1 for q in moduli):
        raise ValueError("Cyclic factor moduli must be positive integers")
    if any(not isinstance(e, int) or not 0 <= e <= n for e in exponents):
        raise ValueError("Row exponents must lie between zero and length")
    target = (0,) * len(moduli) if target is None else tuple(target)
    if len(target) != len(moduli):
        raise ValueError("Target syndrome has the wrong number of factors")
    target = tuple(x % q for x, q in zip(target, moduli))
    tables = []
    stats = {"pair_checks": 0, "peak_states": 0, "levels": []}
    for site, options in enumerate(local_tables):
        table = {}
        for opt in options:
            if not 0 <= opt.bits < 1 << r or len(opt.syndrome) != len(moduli):
                raise ValueError("Malformed local state")
            opt = LocalOption(opt.bits,
                              tuple(x % q for x, q in zip(opt.syndrome, moduli)),
                              opt.nonzero, opt.cost, opt.payload)
            key = (opt.bits, opt.syndrome, opt.nonzero)
            if key not in table or opt.cost < table[key].cost:
                table[key] = Entry(opt.cost, Trace(site=site, option=opt))
        tables.append(table)
        stats["peak_states"] = max(stats["peak_states"], len(table))
    current_exponents = tuple(exponents)
    width = n
    while width > 1:
        half = width // 2
        upper = sum(1 << i for i, e in enumerate(current_exponents) if e >= half)
        lower = ((1 << r) - 1) ^ upper
        folded = []
        for i in range(half):
            out = {}
            for (a, sa, na), ea in tables[i].items():
                for (b, sb, nb), eb in tables[i + half].items():
                    stats["pair_checks"] += 1
                    if (a ^ b) & upper:
                        continue
                    active = ((a ^ b) & lower) | (b & upper)
                    key = (active, group_add(sa, sb, moduli), na or nb)
                    cost = ea.cost + eb.cost
                    if key not in out or cost < out[key].cost:
                        out[key] = Entry(cost, Trace(left=ea.trace, right=eb.trace))
            folded.append(out)
            stats["peak_states"] = max(stats["peak_states"], len(out))
        current_exponents = tuple(e if e < half else e - half
                                  for e in current_exponents)
        tables, width = folded, half
        stats["levels"].append({"length": width, "exponents": current_exponents,
                                "states": sum(map(len, tables))})
    forced_zero = sum(1 << i for i, e in enumerate(current_exponents) if e)
    candidates = [(key, entry) for key, entry in tables[0].items()
                  if not key[0] & forced_zero and key[1] == target
                  and (key[2] or not require_nonzero)]
    if not candidates:
        return None
    _, winner = min(candidates, key=lambda item: (item[1].cost, item[0]))
    answer = Result(winner.cost, _recover(winner.trace, n), stats)
    assert feasible(answer.witness, exponents, moduli, target, require_nonzero)
    assert answer.cost == sum((o.cost for o in answer.witness), Fraction())
    return answer


def ramified_divides(word, exponent):
    """Independent GF(2)[X] long division, with polynomials as bit masks."""
    factor = sum(1 << j for j in range(exponent + 1) if not j & ~exponent)
    while word and word.bit_length() - 1 >= exponent:
        word ^= factor << (word.bit_length() - 1 - exponent)
    return word == 0


def feasible(witness, exponents, moduli=(), target=None, require_nonzero=True):
    target = (0,) * len(moduli) if target is None else tuple(target)
    syndrome = (0,) * len(moduli)
    for opt in witness:
        syndrome = group_add(syndrome, opt.syndrome, moduli)
    if syndrome != tuple(x % q for x, q in zip(target, moduli)):
        return False
    if require_nonzero and not any(opt.nonzero for opt in witness):
        return False
    return all(ramified_divides(sum(((opt.bits >> row) & 1) << i
                                   for i, opt in enumerate(witness)), e)
               for row, e in enumerate(exponents))


def brute(local_tables, exponents, moduli=(), target=None, require_nonzero=True):
    best = None
    for witness in product(*local_tables):
        if feasible(witness, exponents, moduli, target, require_nonzero):
            cost = sum((o.cost for o in witness), Fraction())
            if best is None or cost < best:
                best = cost
    return best


def _random_replays(seed=918273, cases=120):
    rng = random.Random(seed)
    yes = no = 0
    for case in range(cases):
        n, r = rng.choice((1, 2, 4, 8)), rng.randint(1, 3)
        moduli = rng.choice(((), (2,), (3,), (2, 3), (1, 3)))
        exponents = tuple(rng.randint(0, n) for _ in range(r))
        tables = [[LocalOption(rng.randrange(1 << r),
                               tuple(rng.randrange(q) for q in moduli),
                               bool(rng.randrange(2)),
                               Fraction(rng.randint(-3, 14), rng.randint(1, 4)),
                               (case, i, j))
                   for j in range(rng.randint(2, 3 if n == 8 else 5))] for i in range(n)]
        target = tuple(rng.randrange(q) for q in moduli)
        nonzero = bool(rng.randrange(2))
        expected = brute(tables, exponents, moduli, target, nonzero)
        got = solve(tables, exponents, moduli, target, nonzero)
        assert (None if got is None else got.cost) == expected
        yes += got is not None
        no += got is None
    # Same parity and syndrome: an even, nonzero lift must survive the zero lift.
    tables = [[LocalOption(0, (), False, 0, (0,)),
               LocalOption(0, (), True, 4, (2,))]]
    got = solve(tables, (1,))
    assert got is not None and got.cost == 4 and got.witness[0].payload == (2,)
    # Exact ties, zero costs, and a non-surjective syndrome map.
    tie = [[LocalOption(0, (0,), False, 0, (0,)),
            LocalOption(1, (2,), True, 0, (1,))]] * 2
    assert solve(tie, (1,), (4,), (1,)) is None
    assert solve(tie, (1,), (4,), (0,)).cost == 0
    return {"seed": seed, "random_cases": cases, "feasible": yes,
            "infeasible": no, "even_nonzero_and_ties": True}


def _lattice_tables(n, exponents, modulus, alpha, row_weights, cutoff):
    return [[LocalOption(sum((z & 1) << row for row, z in enumerate(values)),
                         (sum(c * z for c, z in zip(row_weights, values))
                          * pow(alpha, i, modulus) % modulus,),
                         any(values), sum(z * z for z in values), values)
             for values in product(range(-cutoff, cutoff + 1), repeat=len(exponents))]
            for i in range(n)]


def _integer_ball(dimension, bound, prefix=()):
    if not dimension:
        yield prefix
        return
    for value in range(-isqrt(bound), isqrt(bound) + 1):
        yield from _integer_ball(dimension - 1, bound - value * value, prefix + (value,))


def _lattice_replay():
    # An actual rank-two Z[zeta_8]-submodule, with row exponents 1,3 and
    # the odd-prime ideal condition f0(2)+3*f1(2)=0 mod17; 2 has order8.
    n, exponents, modulus, alpha, weights = 4, (1, 3), 17, 2, (1, 3)
    tables = _lattice_tables(n, exponents, modulus, alpha, weights, 2)
    got = solve(tables, exponents, (modulus,))
    assert got is not None and got.cost.denominator == 1
    bound = int(got.cost)
    assert isqrt(bound) <= 2  # finite local tables cover the entire winning ball
    best = None
    checked = 0
    for flat in _integer_ball(2 * n, bound):
        checked += 1
        values = tuple(tuple(flat[2 * i:2 * i + 2]) for i in range(n))
        word_options = tuple(LocalOption(sum((z & 1) << r for r, z in enumerate(v)),
                                         (sum(c*z for c, z in zip(weights, v))
                                          * pow(alpha, i, modulus) % modulus,),
                                         any(v), sum(z*z for z in v), v)
                             for i, v in enumerate(values))
        if feasible(word_options, exponents, (modulus,)):
            energy = sum(z*z for z in flat)
            best = energy if best is None else min(best, energy)
    assert best == got.cost
    rotated = [o.payload for o in got.witness]
    for _ in range(2*n):
        options = tuple(LocalOption(sum((z & 1) << r for r, z in enumerate(v)),
                                    (sum(c*z for c, z in zip(weights, v))
                                     * pow(alpha, i, modulus) % modulus,),
                                    any(v), sum(z*z for z in v), v)
                        for i, v in enumerate(rotated))
        assert feasible(options, exponents, (modulus,))
        assert sum(o.cost for o in options) == got.cost
        rotated = [tuple(-z for z in rotated[-1])] + rotated[:-1]
    return {"length": n, "ring_rank": 2, "row_exponents": exponents,
            "cyclic_syndrome_moduli": [modulus], "minimum": bound,
            "witness_by_position": [o.payload for o in got.witness],
            "complete_integer_ball_points_checked": checked,
            "pair_checks": got.stats["pair_checks"],
            "peak_states": got.stats["peak_states"],
            "complete_negacyclic_witness_orbit_checked": True,
            "global_minimum_independently_verified": True}


def _prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def _split_prime_elimination_replay():
    """Check an index-p^(n-1) condition by exhausting its nonzero codewords."""
    n, m, p = 128, 8, 257
    root = next(x for x in range(2, p) if pow(x, n, p) == p - 1)
    # The surviving Fourier coordinate has coefficient ratios root^(-1).
    basis = [pow(root, -j, p) for j in range(n)]
    assert sum(v * pow(root, j, p) for j, v in enumerate(basis)) % p == n
    assert all(sum(v * pow(root, k*j, p) for j, v in enumerate(basis)) % p == 0
               for k in range(3, 2*n, 2))
    def centered(value):
        return (value + p//2) % p - p//2

    nonzero_residue_lower = min(sum(centered(t*v)**2 for v in basis)
                                for t in range(1, p))
    # J = (1-X) has even coefficient sum and minimum 2, attained by 1-X.
    shortest_energy = 2 * p*p
    assert 2**m * p*p <= (n//m)**m
    assert nonzero_residue_lower > shortest_energy
    return {"n": n, "m": m, "p": p, "root": root,
            "nonzero_codewords_checked": p-1,
            "minimum_over_nonzero_residues_before_parity": nonzero_residue_lower,
            "minimum_in_original_ideal": shortest_energy}


def _single_block_replay():
    """Compare the full degree-eight ideal with its degree-four shortening."""
    # J is the kernel of Y -> 2 mod 17. The two blocks lie in J, and
    # divisibility modulo 2 specifies (1-X)^s J R_8 since [R_4:J] is odd.
    # The single block 2(Y-2) has energy 20 and belongs for every s < 8.
    bound = 20
    blocks = []
    for y in _integer_ball(4, bound):
        if sum(c * 2**i for i, c in enumerate(y)) % 17 == 0:
            bits = sum((c & 1) << (2*i) for i, c in enumerate(y))
            blocks.append((sum(c*c for c in y), bits))
    minima = []
    for s in range(8):
        short = min(q for q, bits in blocks if q and ramified_divides(bits, s))
        full = min(q0 + q1 for q0, a in blocks for q1, b in blocks
                   if 0 < q0 + q1 <= bound and ramified_divides(a | (b << 1), s))
        assert full == short
        minima.append(full)
    return {"n": 8, "m": 4, "odd_ideal_index": 17,
            "ramified_exponents": list(range(8)), "full_and_single_block_minima": minima}


def _bch_family_certificates():
    """Finite exact growing-ratio certificates, not large DP executions.

    L has binary exponent1 and consecutive odd spectral zeros at alpha,
    alpha^3,...,alpha^(2ell-1) modulo p. Any ell check columns are a
    weighted Vandermonde, so nonzero mod-p words have support>=ell+1.
    Index is 2*p**ell; q is even. If p is polynomially bounded and
    ell=ceil(log2 n), these inequalities give mu/g=Omega(log n), while
    the explicit syndrome group p**ell has quasipolynomial size.
    """
    report = []
    for n in (8, 16, 32, 64, 128, 256, 512, 1024, 2048):
        ell = n.bit_length() - 1
        p = 2*n + 1
        while not _prime(p):
            p += 2*n
        alpha = next(a for a in range(2, p) if pow(a, n, p) == p-1)
        assert len({pow(alpha, 2*i, p) for i in range(n)}) == n
        nodes = [pow(alpha, 2*i, p) for i in range(ell)]
        vandermonde = 1
        for i in range(ell):
            for j in range(i):
                vandermonde = vandermonde * (nodes[i] - nodes[j]) % p
        assert vandermonde and pow(alpha, 2*n, p) == 1
        index = 2 * p**ell
        lower_mu = 2 * ((ell + 2) // 2)
        assert p*p >= lower_mu
        certified_ratio = 0
        while (certified_ratio + 1)**n * index**2 <= lower_mu**n:
            certified_ratio += 1
        report.append({"n": n, "p": p, "alpha": alpha, "ell": ell,
                       "binary_exponent": 1, "minimum_lower_bound": lower_mu,
                       "gram_determinant": str(index**2),
                       "certified_integer_lower_bound_mu_over_g": certified_ratio,
                       "log2_syndrome_group_order": round(ell*log2(p), 3),
                       "vandermonde_rank_certificate": vandermonde,
                       "large_DP_run": False})
    return report


def self_test():
    return {"scope": "exact finite-local-cost syndrome DP; no arbitrary-metric normalization",
            "random_vs_brute": _random_replays(),
            "actual_lattice": _lattice_replay(),
            "split_prime_elimination": _split_prime_elimination_replay(),
            "single_block_reduction": _single_block_replay(),
            "spectral_zero_growing_ratio_certificates": _bch_family_certificates(),
            "complexity": "O(n*4^r*|G|^2) state-pair checks, O(n*2^r*|G|) backpointers"}


if __name__ == "__main__":
    print(json.dumps(self_test(), indent=2))
