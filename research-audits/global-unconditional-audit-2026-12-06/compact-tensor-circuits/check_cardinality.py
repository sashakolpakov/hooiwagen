"""Independent deterministic checker for the frozen cardinality proof schema.

No builder import and no polynomial identity oracle.  Each accepted transcript
is an instance of the displayed distributive recurrence.  Its endpoint formula
uses P_j(s+1)=(s+1)P_{j-1}(s) and P_j(s)=(s-j)P_{j-1}(s);
these follow by cancelling the identical ordered lists of linear factors.
Only expand_check, restricted to at most five variables, expands coefficients.
"""
from fractions import Fraction
from math import gcd


class CheckError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise CheckError(message)


def integer(value):
    return isinstance(value, int) and not isinstance(value, bool)


def check(cert):
    require(isinstance(cert, dict) and cert.get("schema") == 1,
            "unsupported certificate schema")
    m = cert.get("variables")
    require(integer(m) and m > 0 and m % 2 == 1, "positive odd dimension required")
    nodes = cert.get("nodes")
    require(isinstance(nodes, list) and nodes, "missing circuit")
    values, degrees, reduced_degrees = [], [], []
    variable_ids, bit_sizes = [], []

    def ref(value, upper=None):
        limit = len(nodes) if upper is None else upper
        require(integer(value) and 0 <= value < limit, "invalid node reference")
        return value

    for i, node in enumerate(nodes):
        require(isinstance(node, list) and node, "malformed node")
        op = node[0]
        if op == "c":
            require(len(node) == 3 and all(isinstance(v, str) for v in node[1:]),
                    "malformed rational constant")
            try:
                num, den = int(node[1]), int(node[2])
            except ValueError as exc:
                raise CheckError("noninteger constant encoding") from exc
            require(str(num) == node[1] and str(den) == node[2] and den > 0
                    and gcd(num, den) == 1, "noncanonical rational constant")
            value = Fraction(num, den)
            values.append(value)
            degrees.append(0)
            reduced_degrees.append(-1 if not value else 0)
            bit_sizes.append(max(abs(num).bit_length(), den.bit_length()))
        elif op == "v":
            require(len(node) == 2 and integer(node[1]) and 0 <= node[1] < m,
                    "invalid variable")
            variable_ids.append(i)
            values.append(None)
            degrees.append(1)
            reduced_degrees.append(1)
        else:
            require(op in ("+", "-", "*") and len(node) == 3,
                    "unsupported arithmetic gate")
            left, right = ref(node[1], i), ref(node[2], i)
            lv, rv = values[left], values[right]
            if op == "*":
                degrees.append(degrees[left] + degrees[right])
                rd = (-1 if min(reduced_degrees[left], reduced_degrees[right]) < 0
                      else reduced_degrees[left] + reduced_degrees[right])
                value = (Fraction(0) if lv == 0 or rv == 0 else
                         lv * rv if lv is not None and rv is not None else None)
            else:
                degrees.append(max(degrees[left], degrees[right]))
                rd = max(reduced_degrees[left], reduced_degrees[right])
                value = ((lv + rv if op == "+" else lv - rv)
                         if lv is not None and rv is not None else None)
            if value is not None:
                rd = -1 if not value else 0
            values.append(value)
            reduced_degrees.append(rd)

    def const(index, value):
        index = ref(index)
        require(nodes[index][0] == "c" and values[index] == Fraction(value),
                "wrong explicit rational constant")
        return index

    def binary(index, operation, left=None, right=None):
        index = ref(index)
        node = nodes[index]
        require(len(node) == 3 and node[0] == operation, "wrong gate operation")
        if left is not None:
            require(node[1] == left, "wrong left recurrence reference")
        if right is not None:
            require(node[2] == right, "wrong right recurrence reference")
        return node[1], node[2]

    zero, one = const(cert.get("zero"), 0), const(cert.get("one"), 1)
    variables = cert.get("variable_nodes")
    require(isinstance(variables, list) and len(variables) == m,
            "wrong variable-node list")
    require(variables == variable_ids, "unaccounted variable nodes")
    for i, node in enumerate(variables):
        require(nodes[ref(node)] == ["v", i], "wrong ordered variable")
    stages = cert.get("stages")
    require(isinstance(stages, list) and len(stages) == m, "wrong stage count")
    s, z = zero, zero
    local_steps = 0
    for j, (stage, y) in enumerate(zip(stages, variables), 1):
        require(isinstance(stage, dict) and stage.get("j") == j
                and stage.get("s") == s and stage.get("y") == y,
                "wrong stage linkage")
        steps = stage.get("steps")
        require(isinstance(steps, list) and len(steps) == j + 1,
                "wrong number of product factors")
        av, bv, rv = one, zero, zero
        for a, step in enumerate(steps):
            require(isinstance(step, list) and len(step) == 6, "malformed local step")
            u, v, w, new_a, new_b, new_r = [ref(k) for k in step]
            _, a_node = binary(u, "-", s)
            const(a_node, a)
            binary(v, "+", u, one)
            binary(w, "+", u, y)
            binary(new_a, "*", u, av)
            _, inner = binary(new_b, "+", av)
            binary(inner, "*", v, bv)
            inner, _ = binary(new_r, "+", right=bv)
            binary(inner, "*", w, rv)
            av, bv, rv = new_a, new_b, new_r
            local_steps += 1
        e = ref(stage.get("e"))
        inner, _ = binary(e, "-", right=y)
        binary(inner, "*", y, y)
        factor = ref(stage.get("factor"))
        _, inner = binary(factor, "+", u)
        constant, _ = binary(inner, "*", right=y)
        const(constant, j + 1)
        new_z = ref(stage.get("z"))
        left, right = binary(new_z, "+")
        binary(left, "*", factor, z)
        binary(right, "*", e, rv)
        new_s = ref(stage.get("sum"))
        binary(new_s, "+", s, y)
        s, z = new_s, new_z
    require(cert.get("sum") == s and cert.get("ideal") == z,
            "wrong terminal sum or ideal circuit")

    steps = cert.get("division_steps")
    require(isinstance(steps, list) and len(steps) == m + 1,
            "wrong divided-difference length")
    center, partial, quotient = Fraction(m, 2), Fraction(1), zero
    for a, step in enumerate(steps):
        require(isinstance(step, list) and len(step) == 2, "malformed division step")
        term, next_q = [ref(k) for k in step]
        _, constant = binary(term, "-", s)
        const(constant, a)
        inner, constant = binary(next_q, "+")
        binary(inner, "*", term, quotient)
        const(constant, partial)
        partial *= center - a
        quotient = next_q
    require(partial != 0 and cert.get("normalizer") == str(partial),
            "wrong nonzero normalization")
    require(cert.get("quotient") == quotient, "wrong final quotient")
    equality = ref(cert.get("center_equation"))
    _, constant = binary(equality, "-", s)
    const(constant, center)
    numerator = ref(cert.get("numerator"))
    inner, _ = binary(numerator, "-", right=z)
    binary(inner, "*", equality, quotient)
    output = ref(cert.get("output"))
    _, constant = binary(output, "*", numerator)
    const(constant, 1 / partial)

    return {"status": "PASS", "variables": m, "node_count": len(nodes),
            "local_product_steps": local_steps, "division_steps": len(steps),
            "formal_degree": degrees[output],
            "formal_degree_zero_simplified": reduced_degrees[output],
            "ideal_formal_degree": degrees[z],
            "ideal_degree_zero_simplified": reduced_degrees[z],
            "max_constant_bit_length": max(bit_sizes),
            "sum_constant_bit_lengths": sum(bit_sizes),
            "normalizer_bit_length": max(abs(partial.numerator).bit_length(),
                                         partial.denominator.bit_length()),
            "identity_verification": "deterministic local recurrence derivation",
            "imports_builder": False}


def expand_check(cert):
    """Independent exact coefficient expansion for the two small controls only."""
    check(cert)
    m = cert["variables"]
    require(m in (3, 5), "full expansion is restricted to the frozen small controls")
    origin = (0,) * m
    polynomials = []
    maximum_terms = 0
    for node in cert["nodes"]:
        op = node[0]
        if op == "c":
            value = Fraction(int(node[1]), int(node[2]))
            result = {origin: value} if value else {}
        elif op == "v":
            power = [0] * m
            power[node[1]] = 1
            result = {tuple(power): Fraction(1)}
        elif op in ("+", "-"):
            result = dict(polynomials[node[1]])
            sign = 1 if op == "+" else -1
            for power, value in polynomials[node[2]].items():
                result[power] = result.get(power, 0) + sign * value
        else:
            result = {}
            for left, a in polynomials[node[1]].items():
                for right, b in polynomials[node[2]].items():
                    power = tuple(x + y for x, y in zip(left, right))
                    result[power] = result.get(power, 0) + a * b
        result = {power: value for power, value in result.items() if value}
        polynomials.append(result)
        maximum_terms = max(maximum_terms, len(result))
    require(polynomials[cert["output"]] == {origin: Fraction(-1)},
            "expanded final polynomial is not minus one")
    ideal = polynomials[cert["ideal"]]
    return {"status": "PASS", "variables": m, "output_constant": "-1",
            "maximum_expanded_monomials": maximum_terms,
            "ideal_expanded_monomials": len(ideal),
            "ideal_actual_degree": max(map(sum, ideal)),
            "method": "independent rational coefficient convolution"}
