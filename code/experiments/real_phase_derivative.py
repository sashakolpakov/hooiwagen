"""Acquire a native minimum by adding one inverse Galois derivative layer.

Run with --verify-brute to check the slope tree against direct enumeration of
every real residue. The degree-eight fixture was selected after trials. Its
native LLL basis already attains the minimum. The control tested here uses the
same two fixed translations and only the initial native phase panel.
"""

import argparse
import json
from itertools import product
from math import comb

from flint import fmpz_mod_poly_ctx, fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_support_sphere import sphere
from real_slope_cut_join import physical_real
from real_source_phases import unitary_seed


def divide_by_pi(row):
    """Divide an integral word of even coefficient sum by 1-X exactly."""
    total = sum(row)
    assert total % 2 == 0
    quotient = [row[0] - total // 2]
    for coefficient in row[1:]:
        quotient.append(quotient[-1] + coefficient)
    assert [quotient[0] + quotient[-1]] + [
        quotient[i] - quotient[i - 1] for i in range(1, len(row))
    ] == row
    return quotient


class PhasePanel:
    def __init__(self, n, k, p, seed):
        self.n = n
        self.m = n // 2
        self.modulus = 1 << k
        self.cutoff = n * k + 2
        working_modulus = 2 * self.modulus
        self.ring = fmpz_mod_poly_ctx(working_modulus)
        self.root = self.ring([0, 1])
        self.cyclotomic = self.root**n + 1
        self.sigma_root = self.root.pow_mod(5, self.cyclotomic)
        self.pi_transform = [
            [(-1)**i * comb(j, i) if j >= i else 0 for j in range(n)]
            for i in range(n)
        ]
        generator = self.ring([x * pow(p, -1, working_modulus) for x in seed])
        root_phases = {}
        phase = self.ring([1])
        for exponent in range(n * self.modulus):
            if self.pi_key(phase, self.cutoff) in root_phases:
                break
            current = phase
            for j in range(2 * n):
                key = self.pi_key(current, self.cutoff)
                assert key not in root_phases
                root_phases[key] = (current, (exponent, j))
                current = current * self.root % self.cyclotomic
            phase = phase * generator % self.cyclotomic
        assert self.pi_key(phase, self.cutoff) in root_phases
        self.images = {
            depth: {self.pi_key(z, depth): label for z, label in root_phases.values()}
            for depth in range(1, self.cutoff + 1)
        }

    def pi_key(self, polynomial, depth):
        """Canonical key modulo pi^depth from the coefficients in the pi basis."""
        values = [int(polynomial[i]) for i in range(self.n)]
        return tuple(
            sum(x*y for x, y in zip(row, values)) % (1 << ((depth-i+self.n-1)//self.n))
            for i, row in enumerate(self.pi_transform[:depth])
        )

    def phase_and_derivative(self, slope):
        g = list(slope)
        g[1] += 1
        conjugate = [g[0]] + [-x for x in g[:0:-1]]
        depth = int(sum(g) % 2 == 0)
        if depth:
            g, conjugate = divide_by_pi(g), divide_by_pi(conjugate)
        assert sum(conjugate) % 2 == 1
        inverse_exponent = self.n * self.modulus - 1
        denominator = self.ring(conjugate)
        phase = self.ring(g) * denominator.pow_mod(inverse_exponent, self.cyclotomic)
        phase %= self.cyclotomic
        conjugated_phase = phase.compose_mod(self.sigma_root, self.cyclotomic)
        derivative = phase * conjugated_phase.pow_mod(inverse_exponent, self.cyclotomic)
        derivative %= self.cyclotomic
        return depth, phase, derivative

    def matches(self, slope, real_depth):
        t, c, derivative = self.phase_and_derivative(slope)
        depth = min(self.cutoff, 2 * real_depth + 2 - 2*t)
        images = self.images[depth]
        return depth, images.get(self.pi_key(c, depth)), images.get(self.pi_key(derivative, depth))

    def slope_tree(self, k):
        n, m = self.n, self.m
        integer_ring = fmpz_poly([1] + [0]*(n-1) + [1])
        w = fmpz_poly([2, -1] + [0]*(n-3) + [1])
        steps = []
        for j in range(m*k + 1):
            poly = (w**(j % m) % integer_ring) * (1 << (j // m))
            steps.append(tuple(int(poly[i]) for i in range(n)))
        active = [(0,)*n]
        initial, inverse, checks = {}, {}, 0
        for j, step in enumerate(steps, start=1):
            new = []
            for old in active:
                for slope in (old, tuple(x + y for x, y in zip(old, step))):
                    checks += 1
                    depth, basic, lifted = self.matches(slope, j)
                    if basic is None and lifted is None:
                        continue
                    if j >= k*m and depth == self.cutoff:
                        key = tuple(x % self.modulus for x in slope[:m])
                        if basic is not None:
                            initial[key] = basic
                        if lifted is not None:
                            inverse[key] = lifted
                    else:
                        new.append(slope)
            active = new
        assert not active
        return initial, inverse, checks

    def check_brute(self, k, initial, inverse):
        """Enumerate the complete slope ring and its one possible extra real digit."""
        first, second = set(), set()
        for slope in product(range(self.modulus), repeat=self.m):
            for extra in range(2 if slope[0] & 1 else 1):
                word = physical_real(slope)
                word[0] += extra * self.modulus
                depth, basic, lifted = self.matches(word, k*self.m+1)
                assert depth == self.cutoff
                if basic is not None:
                    first.add(slope)
                if lifted is not None:
                    second.add(slope)
        assert first == set(initial) and second == set(inverse)


def fixed_shift_join(slopes, n, modulus, p, omega, bound):
    """Try all transverse ordered pairs for shifts 0,p or pX,pX+p."""
    ring = fmpz_mod_poly_ctx(modulus)
    root = ring([0, 1])
    cyclotomic = root**n + 1
    data = [(s, ring(physical_real(s))) for s in sorted(slopes)]
    best = None
    best_energy = bound + 1
    checks = 0
    for first, u in data:
        for second, v in data:
            if (first[0] - second[0]) % 2 == 0:
                continue
            diff = v - u
            b = p * diff.pow_mod(n * (modulus // 2)-1, cyclotomic) % cyclotomic
            assert (b * diff) % cyclotomic == ring([p])
            base = (u + root) * b % cyclotomic
            for shift in (0, p):
                checks += 1
                encoded = base - shift * root
                word = tuple((int(encoded[i]) + modulus//2) % modulus - modulus//2 for i in range(n))
                cost = energy(word)
                if 0 < cost < best_energy and evaluate(word, omega, p) == 0:
                    best_energy = cost
                    best = {"word": word, "energy": cost, "first_slope": first,
                            "second_slope": second, "shift_X_coefficient": shift}
    return {"pair_and_shift_checks": checks, "best": best}


def replay(verify_brute=False):
    n, k, p, omega = 8, 3, 337, 191
    modulus = 1 << k
    bound = modulus**2 // 4 - 1
    ring = fmpz_poly([1] + [0]*(n-1) + [1])
    seed, seed_nodes = unitary_seed(n, p, omega, ring)
    assert seed is not None
    panel = PhasePanel(n, k, p, seed)
    initial, inverse, nodes = panel.slope_tree(k)
    if verify_brute:
        panel.check_brute(k, initial, inverse)
    control = fixed_shift_join(initial, n, modulus, p, omega, bound)
    augmented = fixed_shift_join(set(initial) | set(inverse), n, modulus, p, omega, bound)
    for result in (control, augmented):
        hit = result["best"]
        if hit:
            hit["phase_labels"] = [
                {"initial": initial.get(s), "inverse_derivative": inverse.get(s)}
                for s in (hit["first_slope"], hit["second_slope"])
            ]
    rows = reduce_rows(native_basis(n, p, omega), .99)
    outcome = augmented["best"]
    assert outcome is not None
    lower, audit_nodes, stopped = sphere(rows, outcome["energy"] - 1, None)
    assert lower is None and not stopped
    assert control["best"]["energy"] > outcome["energy"]
    return {"input": [n, p, omega], "modulus": modulus, "energy_bound": bound,
            "phase_group_size": len(panel.images[panel.cutoff]), "pi_precision": panel.cutoff,
            "seed_nodes": seed_nodes, "phase_seed_numerator": seed, "phase_seed_denominator": p,
            "prefix_checks": nodes, "base_slopes": len(initial), "inverse_slopes": len(inverse),
            "intersection": len(set(initial) & set(inverse)), "base_control": control,
            "augmented_search": augmented, "direct_slope_check": verify_brute,
            "native_LLL_incumbent": min(map(energy, rows)), "native_audit_nodes": audit_nodes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-brute", action="store_true")
    args = parser.parse_args()
    print(json.dumps(replay(args.verify_brute), indent=2))
