"""Estimate native line mass from split-prime rank coincidences."""

from collections import defaultdict

from flint import arb, fmpq_poly
from foreign_pair_field_line import CAP, ball, residue
from hermitian_crt_ratio_readout import charged_sites
from hermitian_scalar_profile_readout import LOWER_MODULUS
from native_mark_list_recovery import filter_weights


def evaluate(coefficients, root, modulus):
    return sum(c * pow(root, i, modulus) for i, c in enumerate(coefficients)) % modulus


def line_key(left, right, modulus):
    if right:
        return left * pow(right, -1, modulus) % modulus
    return modulus if left else -1


def main():
    weights = filter_weights()
    paths = [
        (word, weights[residue(word)] ** 2)
        for energy, word in ball(CAP)
        if energy == CAP
    ]
    total = sum(weight for _, weight in paths)
    sites = charged_sites()
    weighted_defect = arb(0)
    precision = arb(0)
    gated = []
    for modulus, root in sites:
        marks = defaultdict(arb)
        for word, weight in paths:
            left = evaluate(word[0::2], root, modulus)
            right = evaluate(word[1::2], root, modulus)
            marks[line_key(left, right, modulus)] += weight
        zero = marks.pop(-1, arb(0)) / total
        rank_defect = zero * (2 - zero)
        rank_defect += sum((mass / total) ** 2 for mass in marks.values())
        log_norm = arb(modulus).log()
        precision += log_norm
        weighted_defect += log_norm * rank_defect
        gated.extend(
            (modulus, root, key) for key, mass in marks.items() if 4 * mass > total
        )

    # A filtered root-count lower bound controls TV before the reference run.
    leakage_bound = arb(len(paths)) / 4095**2
    native_lower = total - leakage_bound
    assert native_lower > 0
    filtering_error = 2 * leakage_bound / native_lower
    fee = 4 * arb(CAP).log() / precision
    diagnostic = weighted_defect / precision
    lower = diagnostic - fee - filtering_error
    upper = diagnostic + filtering_error
    assert arb("0.45") < lower < arb("0.5") < upper < arb("0.51")

    # Audit the genuine first shell only after pricing the projected histograms.
    shell = [word for energy, word in ball(CAP) if energy and residue(word) == 0]
    assert len(shell) == 16 and all(sum(c * c for c in word) == CAP for word in shell)
    exact_defects = 0
    for left in shell:
        u, v = (fmpq_poly(list(left[j::2])) for j in range(2))
        for right in shell:
            a, b = (fmpq_poly(list(right[j::2])) for j in range(2))
            exact_defects += not (u * b - v * a) % LOWER_MODULUS
    assert exact_defects == len(shell) ** 2 // 2
    sizes = []
    for modulus, root, key in gated:
        retained = {
            x
            for x in shell
            if line_key(
                evaluate(x[0::2], root, modulus),
                evaluate(x[1::2], root, modulus),
                modulus,
            )
            in {key, -1}
        }
        sizes.append(len(retained))
    assert len(gated) == 88 and len(paths) == 5504 and set(sizes) == {8}
    print(f"{len(sites)} split places, {len(paths)} physical paths")
    print(f"Certified rank-defect interval {float(lower):.6f} to {float(upper):.6f}")
    print(f"{len(gated)} priced one-prime gates with eight native paths each")


if __name__ == "__main__":
    main()
