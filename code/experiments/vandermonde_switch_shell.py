"""Certify a degree-4096 shortest shell for independently switched Fourier checks.

Run with python3 experiments/vandermonde_switch_shell.py. The only exhaustive
lattice search takes place in degree 64. The Vandermonde and energy inequalities
then certify every completion of the unforced switches. A deterministic example
completion is also checked in the original code at every designated root.
"""
from collections import defaultdict
from itertools import combinations_with_replacement, groupby
from math import isqrt
from random import Random

N = 4096
M = 64
P = 114689
BLOCKS = N // M


def primitive_generator(p):
    assert all(p % i for i in range(2, isqrt(p) + 1))
    # For this fixture p-1 = 7 * 2^14.
    assert p - 1 == 7 * 2**14
    return next(g for g in range(2, p)
                if pow(g, (p - 1) // 2, p) != 1 and pow(g, (p - 1) // 7, p) != 1)


def lower_shell(beta, cap):
    """Meet in the middle using the uniquely sorted signed atoms of each word."""
    atom_residues = []
    for i in range(M):
        u, v = pow(beta, i, P), pow(beta, -i, P)
        atom_residues.extend([(u, v), (-u, -v)])
    # An atom numbered 2*i denotes +X^i and 2*i+1 denotes -X^i.
    # Restrict each half to canonical representations and its energy to cap.
    halves = []
    for size in range((cap + 1) // 2 + 1):
        by_residue = defaultdict(list)
        for atom_tuple in combinations_with_replacement(range(2 * M), size):
            if any(i != j and i // 2 == j // 2 for i, j in zip(atom_tuple, atom_tuple[1:])):
                continue
            if sum(len(tuple(run))**2 for _, run in groupby(atom_tuple)) > cap:
                continue
            u = sum(atom_residues[a][0] for a in atom_tuple) % P
            v = sum(atom_residues[a][1] for a in atom_tuple) % P
            by_residue[(u, v)].append(atom_tuple)
        halves.append(by_residue)

    best = cap + 1
    winners = []
    for length in range(1, cap + 1):  # ||x||_1 <= ||x||_2^2 for integers
        k = length // 2
        for (u, v), lefts in halves[k].items():
            rights = halves[length - k].get((-u % P, -v % P), ())
            for left in lefts:
                for right in rights:
                    if left and (left[-1] > right[0] or
                                 left[-1] != right[0] and left[-1] // 2 == right[0] // 2):
                        continue
                    atoms = left + right
                    energy = sum(len(tuple(run))**2 for _, run in groupby(atoms))
                    if energy < best:
                        best, winners = energy, []
                    if energy == best and energy <= cap:
                        winners.append(atoms)
    assert winners and len(winners) == len(set(winners))
    return best, sorted(winners)


def jacobi(g):
    log = [-1] * P
    t = 1
    for i in range(P - 1):
        log[t] = i % (2 * N)
        t = t * g % P
    coeff = [0] * N
    for t in range(2, P):
        j = (log[t] + log[1 - t]) % (2 * N)
        coeff[j % N] += 1 if j < N else -1
    assert sum(a*a for a in coeff) == P
    return coeff


def raw_word(atoms, jac):
    word = [0] * N
    for a in atoms:
        lag = a // 2 * BLOCKS
        sign = 1 if a % 2 == 0 else -1
        for j, v in enumerate(jac):
            word[(j + lag) % N] += (sign if j + lag < N else -sign) * v
    return word


def evaluate(coeff, root):
    value = 0
    for a in reversed(coeff):
        value = (value * root + a) % P
    return value


def run():
    g = primitive_generator(P)
    omega = pow(g, (P - 1) // (2*N), P)
    beta = pow(omega, BLOCKS, P)
    assert pow(omega, N, P) == P - 1 and pow(beta, M, P) == P - 1
    # β^±1 are zeros of -(Y^6+Y^-6)+(Y^12+Y^-12)+(Y^13+Y^-13).
    relation = {6: -1, M-6: 1, 12: 1, M-12: -1, 13: 1, M-13: -1}
    assert all(sum(s*pow(beta, h*i, P) for i, s in relation.items()) % P == 0
               for h in (1, -1))
    cap = sum(v*v for v in relation.values())
    energy, winners = lower_shell(beta, cap)
    # AM-GM in each of the nonzero D^-1 blocks: q >= p^(-4/M).
    # The following integer inequality proves energy * p^(4/M) < protected_length.
    protected = BLOCKS // 2
    assert energy**M * P**4 < protected**M
    active_bound = max(j for j in range(protected) if j**M <= energy**M * P**4)
    forced = set(range(energy)) | set(range(protected, protected + energy))
    assert len(forced) == 2*energy
    rng = Random(20261205)
    switched = sorted(forced | {j for j in range(BLOCKS) if rng.getrandbits(1)})
    checks = set(range(1, N, 2))
    for j in switched:
        u = 1 + 2*M*j
        inverse = 2*N-u
        old, new = (u, inverse) if u in checks else (inverse, u)
        checks.remove(old)
        checks.add(new)
    assert len(checks) == N//2 and not checks.intersection(2*N-u for u in checks)
    # Protected residues for p*x have full consecutive half-intervals. Once x
    # is integral, its added zeros include energy consecutive sites per side.
    # These are geometric Vandermonde rows on any active block supports.
    ratios = [pow(omega, h*2*M, P) for h in (1, -1)]
    assert all(len({pow(ratio, j, P) for j in range(BLOCKS)}) == BLOCKS for ratio in ratios)
    for j in forced:
        u = 1 + 2*M*j
        assert (2*N-u if j < protected else u) in checks
    selected = winners[0]
    word = raw_word(selected, jacobi(g))
    assert sum(a*a for a in word) == P*energy
    assert all(evaluate(word, pow(omega, u, P)) == 0 for u in checks)
    print(f"n={N} m={M} e={BLOCKS} p={P} generator={g} omega={omega} beta={beta}")
    print(f"lower_minimum={energy} lower_shell={len(winners)} "
          f"minimum_witness_atoms={selected}")
    print(f"fractional_active_blocks_at_most={active_bound} protected_run={protected} "
          f"integral_active_blocks_at_most={energy} forced_per_side={energy}")
    print(f"free_switches={BLOCKS-len(forced)} completions={2**(BLOCKS-len(forced))} "
          f"sample_switches={len(switched)} checks_verified={len(checks)}")
    print(f"normalized_minimum={energy} raw_minimum={P*energy} "
          f"shortest_vectors={BLOCKS*len(winners)}")


if __name__ == "__main__":
    run()
