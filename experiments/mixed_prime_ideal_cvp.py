"""Compare the mixed-prime dyadic CVP trellis with an exact PARI ideal and LDL search."""

from ast import literal_eval
from fractions import Fraction
from subprocess import run

from sympy import Matrix

from small_modulus_recovery import bounded_cvp


def scaled_ideal_basis():
    # Build 17 I directly, independently of the congruences used by the trellis.
    script = """
f=x^8+1; nf=nfinit(f); z=Mod(x,f);
u=idealhnf(nf,17,z-3); v=idealhnf(nf,17,z-5); w=idealhnf(nf,5,z^4-2);
j=idealmul(nf,17,idealmul(nf,w,idealdiv(nf,u,v)));
power=matrix(8,8,i,j,polcoef(nf.zk[j],i-1)); basis=power*j;
for(i=1,8,print(Vec(basis[i,])));
"""
    result = run(["gp", "-q", "-f"], input=script, text=True, capture_output=True, check=True)
    assert not result.stderr, result.stderr
    basis = Matrix([literal_eval(row) for row in result.stdout.splitlines()])
    assert abs(basis.det()) == 17**8 * 5**4
    return basis.T.lll().T


def offset_numerator():
    # h mod 17 is (X^8+1)/(X-5). Multiplying by X-3 imposes the extra
    # zero at 3 that makes (X-3)h/17 integral in the ideal P_{17,3}.
    h = [pow(5, 7-i, 17) for i in range(8)]
    return [a - 3*c for a, c in zip([-h[-1], *h[:-1]], h)]


def lifts(residue, target, nonzero):
    # The integer target is twice the desired scaled coordinate.
    period = 17 * 85
    rate = (target - 2*residue) // (2*period)
    options = [residue + period*rate, residue + period*(rate+1)]
    best = min(options, key=lambda y: abs(2*y - target))
    if nonzero and best == 0:
        return (0, period)
    return (best,)


def trellis(target, *, svp):
    order = (0, 4, 2, 6, 1, 5, 3, 7)
    v = offset_numerator()
    best = None
    # The conductor-16 factor uses a single block with one of 17 cosets.
    for shot in range(17):
        prefix = {(0, 0, False): (0, ())}
        for j, i in enumerate(order):
            possible = [(z, y, (2*y - target[i])**2) for z in range(85)
                        for y in lifts(17*z + shot*v[i], target[i], svp)]
            following = {}
            for (s17, s5, flag), (previous, word) in prefix.items():
                for z, y, extra in possible:
                    t5 = (s5 + (1 if i < 4 else 2)*y) % 5
                    if j % 2 and t5:
                        continue
                    state = ((s17 + pow(3, i, 17)*z) % 17, t5, svp and (flag or y != 0))
                    score = previous + extra
                    if state not in following or score < following[state][0]:
                        following[state] = (score, word + (y,))
            prefix = following
        cost, word = prefix[(0, 0, svp)]
        if best is None or cost < best[0]:
            best = (cost, tuple(word[order.index(i)] for i in range(8)), shot)
    return best


def check(basis, target, svp):
    score, word, coset = trellis(target, svp=svp)
    assert all(x.is_Integer for x in basis.inv()*Matrix(word))
    assert score == sum((2*x-u)**2 for x, u in zip(word, target))
    center = [Fraction(x) for x in basis.inv()*Matrix(target)/2]
    gram = (basis.T*basis).tolist()
    points, _ = bounded_cvp(gram, center, Fraction(score, 4))
    if svp:
        points = [x for x in points if any(x)]
    costs = [sum((2*x-u)**2 for x, u in zip(basis*Matrix(p), target)) for p in points]
    assert costs and min(costs) == score
    print(f"{'SVP' if svp else 'CVP'} squared_distance={Fraction(score, 4*17**2)} "
          f"ties={len(points)} selected_coset={coset}")
    return coset


if __name__ == "__main__":
    lattice = scaled_ideal_basis()
    check(lattice, [0]*8, True)
    selected = check(lattice, [41, -19, 34, 22, -37, 20, -36, 44], False)
    assert selected != 0
