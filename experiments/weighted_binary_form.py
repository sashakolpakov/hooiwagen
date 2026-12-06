"""Exact weighted binary-form interpolation on the degree-four fixture.

Run: python3 experiments/weighted_binary_form.py
Repository helpers provide exact rational Gram-LLL and complete sphere search.
SymPy is used only for exact projective polynomial factorization.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt, lcm, prod
import json
import time

from weak_scalar_collapse import leaf_svp
from exact_svp import energy, matmul, matrix_vector, transpose
import sympy as sp


def determinant(matrix):
    a = [list(map(Q, row)) for row in matrix]
    value = Q(1)
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            value = -value
        p = a[j][j]
        value *= p
        for i in range(j+1, len(a)):
            coefficient = a[i][j]/p
            for k in range(j+1, len(a)):
                a[i][k] -= coefficient*a[j][k]
            a[i][j] = Q(0)
    return value


def ga(a=0, b=0):
    return (Q(a), Q(b))


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def neg(a):
    return (-a[0], -a[1])


def mul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def conj(a):
    return (a[0], -a[1])


def norm(a):
    return a[0]*a[0] + a[1]*a[1]


def inv(a):
    s = norm(a)
    assert s
    return (a[0]/s, -a[1]/s)


def power(a, j):
    out = ga(1)
    for _ in range(j):
        out = mul(out, a)
    return out


def evaluate(coeffs, u, v):
    degree = len(coeffs) - 1
    out = ga()
    for j, c in enumerate(coeffs):
        out = add(out, mul(c, mul(power(u, j), power(v, degree-j))))
    return out


def modulo_pi(a):
    return int(a[0]) + 4*int(a[1])


def pi_quotient(a):
    out = mul(a, inv(ga(1, 4)))
    assert all(x.denominator == 1 for x in out)
    return out


def nearest(a):
    return (2*a.numerator + a.denominator)//(2*a.denominator)


def gaussian_gcd(a, b):
    while norm(b):
        c = mul(a, inv(b))
        z = ga(nearest(c[0]), nearest(c[1]))
        a, b = b, add(a, neg(mul(z, b)))
    return a


def primitive_pair(a, b):
    common = lcm(*(x.denominator for x in a+b))
    a = (a[0]*common, a[1]*common)
    b = (b[0]*common, b[1]*common)
    divisor = gaussian_gcd(a, b)
    return mul(a, inv(divisor)), mul(b, inv(divisor))


def binary_coeffs(vector):
    return tuple(ga(vector[2*j], vector[2*j+1])
                 for j in range(len(vector)//2))


def physical_coeffs(coeffs, pi):
    """u=(a+2b)/pi, v=b; pi=1 for the ambient coefficient lattice."""
    degree = len(coeffs)-1
    out = [ga() for _ in coeffs]
    for j, c in enumerate(coeffs):
        c = mul(c, power(inv(pi), j))
        for k in range(j+1):
            out[k] = add(out[k], mul(c, ga(comb(j, k)*2**(j-k))))
    return tuple(out)


def form_gram(degree, native):
    size = 2*(degree+1)
    images = []
    for i in range(size):
        e = [0]*size
        e[i] = 1
        coeffs = binary_coeffs(e)
        images.append(physical_coeffs(coeffs, ga(1, 4)) if native else coeffs)
    return tuple(tuple(sum(mul(images[i][j], conj(images[k][j]))[0] /
                           comb(degree, j) for j in range(degree+1))
                       for k in range(size)) for i in range(size))


def interpolation_lattice(degree, native):
    """One layer Q+,h=1,t=1; determinant/index must be Norm(Q+)=17."""
    size = 2*(degree+1)
    # Native W=(pi, zeta-2), pi=i*(4-i). At Q+, pi/(zeta-2)
    # is -i*(zeta+2), congruent to 1 modulo pi. Thus the normalized
    # component x/L is u+v modulo pi, not u. The other component is a
    # unit times v. Set (u,v)=(-1,1). For ambient R use (a,b)=(-2,1).
    row = [((-1)**j if native else (-2)**j) * unit
           for j in range(degree+1) for unit in (1, 4)]
    columns = []
    for j in range(size):
        e = [0]*size
        if j == 0:
            e[0] = 17
        else:
            e[j] = 1
            e[0] = -(row[j] % 17)
        assert sum(x*y for x, y in zip(row, e)) % 17 == 0
        columns.append(e)
    basis = transpose(tuple(map(tuple, columns)))
    assert abs(determinant(basis)) == 17
    return basis, tuple(row)


def field_pair_to_physical(u, v, native):
    a = add(mul(ga(1, 4), u), mul(ga(-2), v)) if native else u
    b = v
    out = (a[0], b[0], a[1], b[1])
    assert all(x.denominator == 1 for x in out)
    return tuple(int(x) for x in out)


def factor_lines(coeffs, native):
    T = sp.Symbol("T")
    degree = len(coeffs)-1
    polynomial = sum((sp.Rational(c[0].numerator, c[0].denominator) +
                      sp.I*sp.Rational(c[1].numerator, c[1].denominator))*T**j
                     for j, c in enumerate(coeffs))
    content, factors = sp.factor_list(polynomial, T, extension=sp.I)
    assert sp.expand(content*sp.prod(f**e for f, e in factors)-polynomial) == 0
    lines = []
    if sp.degree(polynomial, T) < degree:
        lines.append((ga(1), ga(), "infinity"))
    for factor, multiplicity in factors:
        p = sp.Poly(factor, T, extension=sp.I)
        if p.degree() != 1:
            continue
        ratio = sp.expand(-p.nth(0)/p.nth(1))
        re, im = map(sp.Rational, ratio.as_real_imag())
        a, b = primitive_pair(ga(Q(int(re.p), int(re.q)),
                                  Q(int(im.p), int(im.q))), ga(1))
        lines.append((a, b, str(factor)))
    result = []
    for u, v, label in lines:
        assert evaluate(coeffs, u, v) == ga()
        vector = field_pair_to_physical(u, v, native)
        # A primitive Gaussian pair generates the entire integral line:
        # Euclid supplies coprime coordinates, so no hidden fractional
        # Gaussian multiple is integral. Standard physical norm scales
        # by |z|^2 for z in Z[i].
        minimum = sum(x*x for x in vector)
        assert minimum > 0
        if native:
            assert sum(x*2**j for j, x in enumerate(vector)) % 17 == 0
        result.append({"factor": label, "u": u, "v": v,
                       "line_minimum": minimum, "physical_vector": vector})
    return polynomial, result


def brute_minimum(native, cap):
    radius = isqrt(cap)
    minimum, vectors, visited = None, [], 0
    for x in product(range(-radius, radius+1), repeat=4):
        q = sum(y*y for y in x)
        if not 0 < q <= cap:
            continue
        visited += 1
        if native and sum(y*2**j for j, y in enumerate(x)) % 17:
            continue
        if minimum is None or q < minimum:
            minimum, vectors = q, [x]
        elif q == minimum:
            vectors.append(x)
    return minimum, vectors, visited


def multiply_original(x, y):
    result = [0]*4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            result[(i+j) % 4] += a*b*(-1 if i+j >= 4 else 1)
    return tuple(result)


def original_norm(x):
    columns = [x]
    for _ in range(3):
        columns.append((-columns[-1][-1],) + columns[-1][:-1])
    return determinant(transpose(columns))


def fixture(native, degree):
    gram = form_gram(degree, native)
    basis, row = interpolation_lattice(degree, native)
    constrained = matmul(transpose(basis), matmul(gram, basis))
    # Exact index changes the real Gram determinant by 17^2.
    assert determinant(constrained) == 17**2*determinant(gram)
    expected_determinant = Q(1, prod(comb(degree, j) for j in range(degree+1))**2)
    if native:
        expected_determinant *= Q(17)**(-degree*(degree+1))
    assert determinant(gram) == expected_determinant
    scale = lcm(*(x.denominator for row0 in constrained for x in row0))
    integer_gram = tuple(tuple(int(x*scale) for x in row0) for row0 in constrained)
    found = leaf_svp(integer_gram, node_limit=500000)
    if found["status"] != "SOLVED":
        return {"native": native, "degree": degree, "status": found["status"]}
    vector = matrix_vector(basis, found["vector"])
    coeffs = binary_coeffs(vector)
    value = energy(gram, vector)
    assert value == Q(found["minimum"], scale)
    assert sum(x*y for x, y in zip(row, vector)) % 17 == 0
    residue_value = evaluate(coeffs, ga(-1 if native else -2), ga(1))
    quotient = pi_quotient(residue_value)
    polynomial, lines = factor_lines(coeffs, native)
    original_basis = [field_pair_to_physical(u, v, native)
                      for u, v in ((ga(1), ga()), (ga(0, 1), ga()),
                                   (ga(), ga(1)), (ga(), ga(0, 1)))]
    incumbent = min(sum(x*x for x in column) for column in original_basis)
    # F(x) is a Gaussian integer; Cauchy in the Bombieri metric gives
    # |F(x)|^2 <= value*q(x)^degree.
    gate = value*incumbent**degree
    if gate >= 1:
        return {"native": native, "degree": degree, "status": "NORM_GATE_FAILED",
                "form": str(polynomial), "form_norm": value,
                "gate": gate, "enumeration_nodes": found["enumeration_nodes"]}
    assert lines
    best = min(lines, key=lambda z: (z["line_minimum"], z["physical_vector"]))
    # Independent physical search runs only after the polynomial and
    # every projective child have been acquired.
    truth, minima, visited = brute_minimum(native, incumbent)
    assert best["line_minimum"] == truth
    for x in minima:
        u = mul(add(ga(x[0], x[2]), mul(ga(2), ga(x[1], x[3]))),
                inv(ga(1, 4))) if native else ga(x[0], x[2])
        v = ga(x[1], x[3])
        assert evaluate(coeffs, u, v) == ga()
    if native:
        generator = (-2, 1, 0, 0)
        panel_anchor = multiply_original(generator, generator)
        assert panel_anchor == (4, -4, 1, 0)
        assert original_norm(generator) == 17
        assert original_norm(panel_anchor) == 17**2
        assert sum(x*x for x in panel_anchor) == 33 > truth
        # Because L=(zeta-2)R, the cofactor ideal of this anchor is Q+.
        # Its normalized left coordinate is u+v, zero mod pi.
        anchor_u, anchor_v = ga(0, 1), ga(-4)
        assert (modulo_pi(add(anchor_u, anchor_v)) % 17) == 0
        anchor_value = evaluate(coeffs, anchor_u, anchor_v)
        anchor_quotient = pi_quotient(anchor_value)
    else:
        panel_anchor = (-2, 1, 0, 0)
        assert original_norm(panel_anchor) == 17
        assert sum(x*x for x in panel_anchor) == 5 > truth
        anchor_value = evaluate(coeffs, ga(-2), ga(1))
        anchor_quotient = pi_quotient(anchor_value)
    return {"native": native, "degree": degree, "partial_weight_t": 1,
            "layer_height": 1, "layer_prime_norm": 17, "coefficient_index": 17,
            "form": str(polynomial), "form_norm": value, "strict_norm_gate": gate,
            "interpolation_quotient_by_1_plus_4i": quotient,
            "strictly_nonminimal_panel_anchor": panel_anchor,
            "panel_anchor_energy": sum(x*x for x in panel_anchor),
            "form_at_panel_anchor": anchor_value,
            "panel_anchor_form_quotient": anchor_quotient,
            "unweighted_gram_determinant": determinant(gram),
            "weighted_gram_determinant": determinant(constrained),
            "integral_gram_scale_bits": scale.bit_length(),
            "incumbent_from_supplied_basis": incumbent,
            "children": lines, "recovered_minimum": truth,
            "recovered_vector": best["physical_vector"],
            "independent_minima": len(minima), "independent_ball_points": visited,
            "auxiliary_exact_enumeration_nodes": found["enumeration_nodes"],
            "status": "PASS"}


def main():
    started = time.perf_counter()
    assert pow(2, 4, 17) == 16 and pow(2, 8, 17) == 1
    # 2-zeta is a strictly nonminimal input in R_4, norm 5 and field norm 17.
    ambient = fixture(False, 4)
    lower_gates = [fixture(True, degree) for degree in (4, 6)]
    native = fixture(True, 8)
    print(json.dumps({"ambient": ambient, "native_lower_degree_gates": lower_gates,
                      "native": native,
                      "seconds": time.perf_counter()-started,
                      "sympy_version": sp.__version__,
                      "scope": "exact finite replay, no quantum interpolation oracle"},
                     default=str, indent=2))
    assert ambient["status"] == "PASS"
    assert native["status"] == "PASS"


if __name__ == "__main__":
    main()
