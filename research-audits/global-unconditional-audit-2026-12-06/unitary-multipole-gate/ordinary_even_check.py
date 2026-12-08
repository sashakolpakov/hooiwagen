"""Even-index control: Householder image of Z^4, with two zero-cost choices."""
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def main():
    # B=I-J/2 is orthogonal.  A=L∩Z^4 is the even-coordinate-sum lattice.
    matrix = [[Fraction(i == j)-Fraction(1, 2) for j in range(4)] for i in range(4)]
    assert all(sum(matrix[k][i]*matrix[k][j] for k in range(4)) == (i == j)
               for i in range(4) for j in range(4))
    theta = [0, 0, 0]
    fibers = []
    for D, a, target in ((1, [0]*4, 0), (2, [-1]*4, 1)):
        k0 = sum(x*x for x in a)//D
        assert sum(x*x for x in a) % D == 0
        cap = 2*D-k0
        table = {(0, 0): 1}
        peak = 1
        for coordinate in a:
            new = {}
            for (cost, parity), count in table.items():
                for u in range(-2, 3):
                    increment = D*u*u+2*coordinate*u
                    assert increment >= 0
                    next_cost = cost+increment
                    if next_cost <= cap:
                        key = (next_cost, (parity+u) % 2)
                        new[key] = new.get(key, 0)+count
            table = new
            peak = max(peak, len(table))
        counts = [0, 0, 0]
        for (cost, parity), count in table.items():
            if parity == target:
                assert (k0+cost) % D == 0
                counts[(k0+cost)//D] += count
        theta = [x+y for x, y in zip(theta, counts)]
        fibers.append({'D': D, 'theta': counts, 'peak_states': peak})
    direct = [0, 0, 0]
    for z in product(range(-1, 2), repeat=4):
        energy = sum(x*x for x in z)
        if energy <= 2:
            x = [sum(row[j]*z[j] for j in range(4)) for row in matrix]
            assert sum(t*t for t in x) == energy
            direct[energy] += 1
    assert theta == direct == [1, 8, 24]
    characters = 0
    for moduli in ((2,), (4,), (2, 4), (6, 10)):
        elements = list(product(*(range(m) for m in moduli)))
        N = len(elements)
        for t in elements:
            D = lcm(*(Fraction(a, m).denominator for a, m in zip(t, moduli)))
            values = {}
            for x in elements:
                c = sum((Fraction(2*a*b, m) for a, b, m in zip(t, x, moduli)), Fraction()) % 1
                values[c] = values.get(c, 0)+1
            order = D//gcd(D, 2)
            assert len(values) == order
            assert set(values.values()) == {N//order}
            characters += 1
    return {'status': 'PASS', 'n': 4, 'intersection_index': 2,
            'theta': theta, 'denominator_fibers': fibers,
            'zero_cost_options_retained_in_nonzero_fiber': [0, 1],
            'even_group_characters_checked': characters}


if __name__ == '__main__':
    output = main()
    (HERE/'ordinary_even_results.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps(output, indent=2))
