"""Exact coherent scalar-extension checks for cyclotomic phase states.

Phase exponents are integers modulo Q; success probabilities are Fractions.
The complete basis permutation is checked, including its rejected branch.
The tests include arbitrary hidden secrets and nonorthogonal integral bases.
They do not prepare phase samples hiding an unknown shortest lattice vector.
"""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import random

from ramified_filtration import shift, matrix_vector, random_module_operator


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def geometric(action, length, secret):
    result, power = (0,) * len(secret), secret
    points = [result]
    for _ in range(length):
        result = add(result, power)
        points.append(result)
        power = action(power)
    return points


def twist(action, vector):
    half = len(vector) // 2
    return action(vector[half:]) + vector[:half]


def branch_permutation(m, a, b):
    difference = (b - a) % m
    if difference < 2:
        return 2 * a + difference
    return 2 * m + a * (m - 2) + difference - 2


def inverse_permutation(m, index):
    if index < 2 * m:
        a, difference = divmod(index, 2)
    else:
        a, difference = divmod(index - 2 * m, m - 2)
        difference += 2
    return a, (a + difference) % m


def deterministic_permutation(m, a, b):
    difference = (b - a) % m
    outcome, parity = divmod(difference, 2)
    return outcome * (2 * m) + 2 * a + parity


def inverse_deterministic_permutation(m, index):
    outcome, lifted_index = divmod(index, 2 * m)
    a, parity = divmod(lifted_index, 2)
    return a, (a + 2 * outcome + parity) % m


def check_case(n, r, modulus):
    rng = random.Random(20261207 + 100 * n + 10 * r + modulus)
    d, m = n * r, 2 * n
    shears = ((0, d - 1, 3), (d - 1, 0, -2), (1, 0, 1)) if d > 1 else ()

    def change(x):
        x = list(x)
        for i, j, c in shears:
            x[i] += c * x[j]
        return tuple(x)

    def inverse_change(x):
        x = list(x)
        for i, j, c in reversed(shears):
            x[i] -= c * x[j]
        return tuple(x)

    def scalar(x):
        return inverse_change(shift(change(x), n))

    columns = [scalar(tuple(int(i == j) for i in range(d))) for j in range(d)]

    def dual_scalar(x):
        return tuple(sum(a * b for a, b in zip(x, column)) % modulus for column in columns)

    operator = random_module_operator(n, r, rng)

    def pairing(x, y):
        xx, yy = change(x), change(y)
        bx, by = matrix_vector(operator, xx), matrix_vector(operator, yy)
        return sum(a * b for a, b in zip(xx, yy)) + sum(a * b for a, b in zip(bx, by))

    def product_pairing(x, y):
        return pairing(x[:d], y[:d]) + pairing(x[d:], y[d:])

    permutation = [branch_permutation(m, a, b) for a in range(m) for b in range(m)]
    assert sorted(permutation) == list(range(m * m))
    assert all(inverse_permutation(m, branch_permutation(m, a, b)) == (a, b)
               for a in range(m) for b in range(m))
    successes = sum(index < 2 * m for index in permutation)
    assert successes == 2 * m
    probability = Fraction(successes, m * m)
    assert probability == Fraction(1, n)

    deterministic = [deterministic_permutation(m, a, b) for a in range(m) for b in range(m)]
    assert sorted(deterministic) == list(range(m * m))
    assert all(inverse_deterministic_permutation(m, deterministic_permutation(m, a, b)) == (a, b)
               for a in range(m) for b in range(m))
    assert all(sum(index // (2 * m) == outcome for index in deterministic) == 2 * m
               for outcome in range(n))

    checks, trajectory_checks, deterministic_checks = 0, 0, 0
    for _ in range(5):
        s = tuple(rng.randrange(-3, 4) for _ in range(d))
        assert inverse_change(change(s)) == s
        y = tuple(rng.randrange(modulus) for _ in range(d))
        z = tuple(rng.randrange(modulus) for _ in range(d))
        old = geometric(scalar, m, s)
        new_secret, new_label = s + (0,) * d, z + y
        new = geometric(lambda x: twist(scalar, x), 2 * m, new_secret)
        assert old[-1] == (0,) * d
        assert new[-1] == (0,) * (2 * d)
        for a in range(m):
            assert new[2 * a] == old[a] + old[a]
            assert new[2 * a + 1] == old[a + 1] + old[a]
            trajectory_checks += 2
            for parity in (0, 1):
                b = (a + parity) % m
                exponent = (pairing(y, old[a]) + pairing(z, old[b])) % modulus
                index = branch_permutation(m, a, b)
                assert index == 2 * a + parity
                assert product_pairing(new_label, new[index]) % modulus == exponent
                # Also check the nondegenerate standard dual pairing, which
                # need not equal the lattice's metric pairing modulo Q.
                dual_exponent = (sum(u * v for u, v in zip(y, old[a])) +
                                 sum(u * v for u, v in zip(z, old[b]))) % modulus
                assert sum(u * v for u, v in zip(new_label, new[index])) % modulus == dual_exponent
                checks += 2
        # The input metric is genuinely J-invariant even in the sheared basis.
        assert pairing(scalar(s), scalar(s)) == pairing(s, s)
        # Full tensor-state squared norm is one; retained amplitudes have
        # squared magnitude 1/m^2 before normalization and 1/(2m) afterward.
        assert Fraction(successes, m * m) == probability
        assert Fraction(1, m * m) / probability == Fraction(1, 2 * m)
        z_powers = [z]
        for _ in range(m):
            z_powers.append(dual_scalar(z_powers[-1]))
        assert z_powers[-1] == z
        fy = [sum(a * b for a, b in zip(y, p)) for p in old]
        fz = [sum(a * b for a, b in zip(z, p)) for p in old]
        for outcome in range(n):
            lifted_label = z_powers[2 * outcome] + y
            global_phase = fz[2 * outcome]
            for j in range(2 * m):
                a, parity = divmod(j, 2)
                b = (a + 2 * outcome + parity) % m
                assert deterministic_permutation(m, a, b) == outcome * (2 * m) + j
                lifted_phase = sum(u * v for u, v in zip(lifted_label, new[j]))
                assert (fy[a] + fz[b] - global_phase - lifted_phase) % modulus == 0
                deterministic_checks += 1
    return {"degree_before": n, "degree_after": 2 * n, "module_rank": r,
            "phase_modulus": modulus, "nonorthogonal_input_basis": bool(shears),
            "full_unitary_permutation_dimension": m * m,
            "accepted_basis_pairs": successes, "success_probability": str(probability),
            "trajectory_checks": trajectory_checks, "exact_phase_checks": checks,
            "deterministic_measurement_outcomes": n,
            "every_outcome_has_a_valid_lift": True,
            "deterministic_all_outcome_phase_checks": deterministic_checks,
            "deterministic_input_copies_per_output": 2,
            "rejected_branch_included_in_permutation_check": True}


def check_coset_density(n, modulus):
    """Check the full mixed coset output, including even/odd coherences.

    A uniform ensemble of labelled Fourier phase states is transformed back
    to the position basis. The exact density matrix must equal the uniform
    mixture over offsets of the desired lifted cyclotomic coset states.
    """
    assert modulus in (2, 4)
    d, m = n, 4 * n
    secret = tuple(int(i == 0) - int(i == 1) for i in range(d)) + (0,) * d
    scalar = lambda x: shift(x, n)
    old_secret = secret[:d]
    old = geometric(scalar, m // 2, old_secret)
    points = geometric(lambda x: twist(scalar, x), m, secret)
    labels = list(product(range(modulus), repeat=2 * d))
    size = len(labels)
    units = ((1, 0), (-1, 0)) if modulus == 2 else ((1, 0), (0, 1), (-1, 0), (0, -1))
    target = {}
    for offset in labels:
        positions = [tuple((a + b) % modulus for a, b in zip(offset, p)) for p in points[:m]]
        for j in range(m):
            for k in range(m):
                key = (j, positions[j], k, positions[k])
                target[key] = target.get(key, Fraction(0)) + Fraction(1, m * size)
    old_labels = list(product(range(modulus), repeat=d))
    columns = [scalar(tuple(int(i == j) for i in range(d))) for j in range(d)]
    def dual(x):
        return tuple(sum(a * b for a, b in zip(x, column)) % modulus for column in columns)
    entries, cross_parity = 0, 0
    for outcome in range(n):
        input_terms = []
        for y in old_labels:
            for z in old_labels:
                transformed = z
                for _ in range(2 * outcome):
                    transformed = dual(transformed)
                label = transformed + y
                phases = []
                for j in range(m):
                    a, c = divmod(j, 2)
                    b = (a + 2 * outcome + c) % (m // 2)
                    phases.append(sum(x * t for x, t in zip(y, old[a])) +
                                  sum(x * t for x, t in zip(z, old[b])))
                input_terms.append((label, phases))
        assert sorted(label for label, _ in input_terms) == labels
        for j in range(m):
            for k in range(m):
                for a in labels:
                    for b in labels:
                        difference = tuple(aa - bb for aa, bb in zip(a, b))
                        real = imag = 0
                        for label, phases in input_terms:
                            exponent = (phases[j] - phases[k] -
                                        sum(x * y for x, y in zip(label, difference))) % modulus
                            z = units[exponent]
                            real, imag = real + z[0], imag + z[1]
                        actual = Fraction(real, m * size * size)
                        assert imag == 0 and actual == target.get((j, a, k, b), Fraction(0))
                        entries += 1
                        if actual and j % 2 != k % 2:
                            cross_parity += 1
    assert cross_parity > 0
    return {"degree_before": n, "degree_after": 2 * n, "phase_modulus": modulus,
            "lifted_coefficient_group_size": size, "density_matrix_entries_checked": entries,
            "every_measurement_outcome_checked": True,
            "nonzero_cross_parity_entries_checked": cross_parity,
            "full_output_coset_density_equals_target_exactly": True}


def main():
    cases = [check_case(n, r, q) for n in (1, 2, 4, 8, 16, 32)
             for r in (1, 2) for q in (4, 8)]
    density_cases = [check_coset_density(n, q) for n, q in ((1, 2), (1, 4), (2, 2))]
    costs, copies = [], 1
    for k in range(13):
        if k:
            copies *= 2 ** k
        assert copies == 2 ** (k * (k + 1) // 2)
        assert copies <= 2 ** (k * k)
        costs.append({"tower_depth": k, "degree": 2 ** k,
                      "baseline_expected_binary_input_copies": str(copies),
                      "deterministic_binary_input_copies": 2 ** k})
    result = {"cases": cases, "coset_density_checks": density_cases, "cost_recurrence": costs,
              "all_phase_and_probability_checks_use_exact_arithmetic": True,
              "output_label_is_a_bijection_of_the_two_input_labels": "(y,z) -> ((J^T)^(2a) z,y)",
              "deterministic_scalar_extension_uses_no_postselection": True,
              "secret_transport": "s -> (s,0)",
              "input_samples_with_common_hidden_secret_are_required": True,
              "unknown_shortest_vector_state_factory_implemented": False,
              "universal_quantum_svp_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"cases": len(cases),
                      "exact_phase_checks": sum(c["exact_phase_checks"] for c in cases),
                      "deterministic_all_outcome_phase_checks": sum(c["deterministic_all_outcome_phase_checks"]
                                                                   for c in cases),
                      "exact_coset_density_entries_checked": sum(c["density_matrix_entries_checked"]
                                                                 for c in density_cases),
                      "all_checks_passed": True, "results": str(target)}), flush=True)


if __name__ == "__main__":
    main()
