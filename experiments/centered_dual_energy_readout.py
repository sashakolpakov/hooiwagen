"""Recover shell counts from one enclosed dual Gaussian mean (python-flint)."""

from math import isqrt

from flint import arb, ctx


def dual_axis_mean(gram_entry, width_sq, cutoff, base_width_sq=None):
    """Enclose the dual mean, optionally by reweighting one base distribution."""
    decay = arb.pi() / (gram_entry * width_sq)
    if base_width_sq is None:
        base_width_sq = width_sq
    base_decay = arb.pi() / (gram_entry * base_width_sq)
    mass = arb(1)
    energy = arb(0)
    for j in range(1, cutoff + 1):
        base_weight = 2 * (-base_decay * j**2).exp()
        importance = (-(decay - base_decay) * j**2).exp()
        weight = base_weight * importance
        mass += weight
        energy += weight * j**2 / gram_entry

    h = cutoff + 1
    first_weight = 2 * (-decay * h**2).exp()
    ratio = (-decay * (2 * h + 1)).exp()
    assert 4 * ratio < 1
    mass += arb(0, first_weight / (1 - ratio))
    energy += arb(0, first_weight * h**2 / (gram_entry * (1 - 4 * ratio)))
    return energy / mass


def virtual_temperature_coefficients(gram_diagonal, width_sq, cap):
    """Check the local interpolation from enclosed, reweighted scalar means."""
    dimension = len(gram_diagonal)
    degree = 2 * cap
    delta = arb(1) / (8 * (cap + 1) * dimension)
    r = (-arb.pi() * width_sq).exp()
    nodes = []
    means = []
    for i in range(degree + 1):
        shifted = width_sq - i * delta
        nodes.append((arb.pi() * i * delta).exp())
        dual_mean = sum(dual_axis_mean(g, shifted, 100, width_sq) for g in gram_diagonal)
        means.append((dimension * shifted / (2 * arb.pi()) - dual_mean) / shifted**2)
    coeffs = [arb(0)] * (degree + 1)
    for i, (x, y) in enumerate(zip(nodes, means)):
        poly = [arb(1)]
        denom = arb(1)
        for j, other in enumerate(nodes):
            if j == i:
                continue
            poly = [a - other * b for a, b in zip([0] + poly, poly + [0])]
            denom *= x - other
        coeffs = [c + y * a / denom for c, a in zip(coeffs, poly)]
    A = (dimension + 1)**2
    tail = 2 * (200 * dimension)**degree * (12 * A)**(degree + 1) * r**(cap + 1)
    assert tail < arb(1) / 32
    rounded = []
    for j in range(cap + 1):
        val = coeffs[j] / r**j + arb(0, tail)
        integer = (val + arb(1) / 2).floor().unique_fmpz()
        assert integer is not None and abs(val - integer) < arb(1) / 4
        rounded.append(int(integer))
    return rounded


def main():
    ctx.prec = 1024
    cap = 8
    width_sq = 12
    gram_diagonal = (1, 2)
    dimension = len(gram_diagonal)
    u = (-arb.pi() * width_sq).exp()
    mean = sum(dual_axis_mean(g, width_sq, 100) for g in gram_diagonal)
    reading = (dimension * width_sq / (2 * arb.pi()) - mean) / width_sq**2

    # The normalized scalar series has coefficients bounded by (4A)^j:
    # on radius 1/(4A), |zZ'/Z| <= (4/9)/(2/3) < 1.
    growth = 4 * (dimension + 1)**2
    assert growth**(cap + 1) * u / (1 - growth * u) < arb(1) / 16
    normalized = [0]
    counts = [1]
    for j in range(1, cap + 1):
        residual = (reading - sum(c * u**k for k, c in enumerate(normalized))) / u**j
        coeff = (residual + arb(1) / 2).floor().unique_fmpz()
        assert coeff is not None and abs(residual - coeff) < arb(1) / 4
        normalized.append(int(coeff))
        scaled = sum(normalized[k] * counts[j-k] for k in range(1, j + 1))
        assert scaled % j == 0
        counts.append(scaled // j)

    reference = [0] * (cap + 1)
    for x in range(-isqrt(cap), isqrt(cap) + 1):
        for y in range(-isqrt(cap // 2), isqrt(cap // 2) + 1):
            grade = x*x + 2*y*y
            if grade <= cap:
                reference[grade] += 1
    assert counts == reference
    assert virtual_temperature_coefficients(gram_diagonal, width_sq, cap) == normalized
    print(f"dual mean enclosed at squared width {width_sq}, cutoff 100, {ctx.prec} bits")
    print(f"normalized coefficients: {normalized}")
    print(f"shell counts for x²+2y²: {counts}")
    print(f"{2*cap+1} nearby temperatures reweighted from the same width; all coefficients agree")


if __name__ == "__main__":
    main()
