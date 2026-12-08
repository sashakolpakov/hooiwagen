"""Construct shared exact Boolean-cardinality refutations; no assignment search."""
from fractions import Fraction


class Circuit:
    def __init__(self):
        self.nodes = []
        self.constants = {}

    def put(self, node):
        self.nodes.append(node)
        return len(self.nodes) - 1

    def const(self, value):
        value = Fraction(value)
        if value not in self.constants:
            self.constants[value] = self.put(
                ["c", str(value.numerator), str(value.denominator)])
        return self.constants[value]

    def var(self, index):
        return self.put(["v", index])

    def add(self, left, right):
        return self.put(["+", left, right])

    def sub(self, left, right):
        return self.put(["-", left, right])

    def mul(self, left, right):
        return self.put(["*", left, right])


def build(m):
    assert m > 0 and m % 2 == 1
    c = Circuit()
    zero, one = c.const(0), c.const(1)
    variables = [c.var(i) for i in range(m)]
    s, z = zero, zero
    stages = []
    for j, y in enumerate(variables, 1):
        a_value, b_value, r_value = one, zero, zero
        steps = []
        for a in range(j + 1):
            u = c.sub(s, c.const(a))
            v = c.add(u, one)
            w = c.add(u, y)
            new_a = c.mul(u, a_value)
            new_b = c.add(a_value, c.mul(v, b_value))
            new_r = c.add(c.mul(w, r_value), b_value)
            steps.append([u, v, w, new_a, new_b, new_r])
            a_value, b_value, r_value = new_a, new_b, new_r
        e = c.sub(c.mul(y, y), y)
        factor = c.add(u, c.mul(c.const(j + 1), y))
        new_z = c.add(c.mul(factor, z), c.mul(e, r_value))
        new_s = c.add(s, y)
        stages.append({"j": j, "s": s, "y": y, "steps": steps,
                       "e": e, "factor": factor, "z": new_z,
                       "sum": new_s})
        s, z = new_s, new_z

    center = Fraction(m, 2)
    partial_value = Fraction(1)
    quotient = zero
    division_steps = []
    for a in range(m + 1):
        t = c.sub(s, c.const(a))
        new_quotient = c.add(c.mul(t, quotient), c.const(partial_value))
        division_steps.append([t, new_quotient])
        partial_value *= center - a
        quotient = new_quotient
    assert partial_value
    equality = c.sub(s, c.const(center))
    numerator = c.sub(c.mul(equality, quotient), z)
    output = c.mul(numerator, c.const(1 / partial_value))
    return {"schema": 1, "variables": m, "nodes": c.nodes,
            "zero": zero, "one": one, "variable_nodes": variables,
            "stages": stages, "division_steps": division_steps,
            "sum": s, "ideal": z, "quotient": quotient,
            "center_equation": equality, "numerator": numerator,
            "normalizer": str(partial_value), "output": output}
