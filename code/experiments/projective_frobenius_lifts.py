"""Price bounded-precision projective prefixes of a supplied Frobenius equation.

Run with python3; requires python-flint for residue-field polynomial root finding.
The two charts use W_T(F_9) or W_T(F_81), modeled by unramified cyclotomic
rings. Counting first-shell words in the degree-four native example is a
separate small exhaustive audit. No relation is learned from these words.
"""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import comb, isqrt

from flint import fmpz_mod_poly_ctx, fq_default_poly_ctx


class Unramified:
    def __init__(self, order, precision):
        # ord_4(3)=2, ord_5(3)=4. Arithmetic uses the integral power basis.
        self.polynomial = {4: (1, 0, 1), 5: (1, 1, 1, 1, 1)}[order]
        self.degree = len(self.polynomial) - 1
        self.precision = precision
        self.modulus = 3**precision
        self.one = self.integer(1)
        self.zero = self.integer(0)
        self.theta = (0, 1) + (0,) * (self.degree - 2)
        self.images = [self.power(self.theta, 3*i) for i in range(self.degree)]
        self.field_polys = fq_default_poly_ctx(
            modulus=fmpz_mod_poly_ctx(3)(list(self.polynomial)), var="w"
        )

    def integer(self, n):
        return (n % self.modulus,) + (0,) * (self.degree - 1)

    def add(self, x, y):
        return tuple((a+b) % self.modulus for a,b in zip(x,y,strict=True))

    def scale(self, n, x):
        return tuple(n*a % self.modulus for a in x)

    def mul(self, x, y):
        d = self.degree
        coeff = [0] * (2*d - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                coeff[i+j] += a*b
        for i in range(2*d-2, d-1, -1):
            for j, c in enumerate(self.polynomial[:-1]):
                coeff[i-d+j] -= coeff[i]*c
        return tuple(a % self.modulus for a in coeff[:d])

    def power(self, x, n):
        out = self.one
        while n:
            if n & 1:
                out = self.mul(out,x)
            x = self.mul(x,x)
            n //= 2
        return out

    def sigma(self, x):
        # Characteristic-zero lift acts on theta by theta -> theta^3.
        return tuple(sum(a*y[j] for a,y in zip(x,self.images,strict=True)) % self.modulus
                     for j in range(self.degree))

    def conjugates(self, x, size):
        values = [x]
        for _ in range(size-1):
            values.append(self.sigma(values[-1]))
        return values

    def valuation(self, x):
        for j in range(self.precision):
            if any(a % (3**(j+1)) for a in x):
                return j
        return self.precision


def charts(degrees, terms):
    # H on (lambda:1) and (1:lambda) where the latter requires lambda in 3S.
    reciprocal = {tuple(d-e for d,e in zip(degrees,exps,strict=True)): coeff
                  for exps,coeff in terms.items()}
    return terms, reciprocal


def evaluate(ring, poly, x):
    conj = ring.conjugates(x,len(next(iter(poly))))
    result = ring.zero
    for exps, coeff in poly.items():
        for value, power in zip(conj,exps,strict=True):
            if power:
                coeff = ring.mul(coeff,ring.power(value,power))
        result = ring.add(result,coeff)
    return result


@dataclass
class Cost:
    field_polynomials: int = 0
    high_content_nodes: int = 0
    max_degree: int = 0
    max_next_digits: int = 0


def next_digits(ring, poly, origin, depth, cost):
    """Taylor translate formally, divide coefficient content, factor over k."""
    conj = ring.conjugates(origin,len(next(iter(poly))))
    translated = {}
    for exps, coeff in poly.items():
        for js in product(*(range(i+1) for i in exps)):
            term = coeff
            for x, i, j in zip(conj,exps,js,strict=True):
                term = ring.scale(comb(i,j),ring.mul(term,ring.power(x,i-j)))
            term = ring.scale(3**(depth*sum(js)),term)
            translated[js] = ring.add(translated.get(js,ring.zero),term)
    content = min(ring.valuation(z) for z in translated.values())
    total_degree = max(map(sum,poly))
    assert content <= depth*total_degree < ring.precision
    cost.high_content_nodes += content > depth
    # Distinct exponent vectors map to distinct integers before field evaluation.
    exponents = {sum(j*3**i for i,j in enumerate(js)): z for js,z in translated.items()}
    assert len(exponents) == len(translated)
    residue = ring.field_polys.base_field()
    coefficients = [residue(0)] * (max(exponents)+1)
    for power, z in exponents.items():
        coefficients[power] = residue([a//(3**content) % 3 for a in z])
    digit_test = ring.field_polys(coefficients)
    assert not digit_test.is_zero()
    roots = [tuple(map(int,r.to_list())) for r,_ in digit_test.roots()]
    cost.field_polynomials += 1
    cost.max_degree = max(cost.max_degree,digit_test.degree())
    cost.max_next_digits = max(cost.max_next_digits,len(roots))
    return roots


def lift(ring, degrees, terms, digits):
    assert all(0 <= d <= 2 for d in degrees)
    assert min(ring.valuation(z) for z in terms.values()) == 0
    cost = Cost()
    result = set()
    layer_sizes = [0] * digits
    for index,poly in enumerate(charts(degrees,terms)):
        assert ring.precision > (digits-1)*max(map(sum,poly))
        prefixes = {ring.zero}
        for depth in range(digits):
            longer = set()
            for origin in prefixes:
                for delta in next_digits(ring,poly,origin,depth,cost):
                    if index and depth == 0 and delta != ring.zero:
                        continue
                    longer.add(ring.add(origin,ring.scale(3**depth,delta)))
            prefixes = longer
            layer_sizes[depth] += len(prefixes)
        result.update((index,x) for x in prefixes)
    return result, layer_sizes, cost


def all_projective(ring, precision):
    for x in product(range(3**precision),repeat=ring.degree):
        yield 0,x
        if all(a % 3 == 0 for a in x):
            yield 1,x


def fixed_square(ring, step):
    degrees = (2,) + (0,)*(step-1) + (2,)
    terms = {(j,) + (0,)*(step-1) + (2-j,): ring.integer(c)
             for j,c in enumerate((1,-2,1))}
    return degrees,terms


def exhaustive_high_precision():
    ring = Unramified(4,3)
    degrees,terms = fixed_square(ring,1)
    mixed = dict(terms)
    mixed[(0,2)] = ring.integer(1+9)
    coefficients = (terms, mixed, {(0,0):ring.one, (1,0):ring.theta, (0,1):ring.one})
    for case,poly in enumerate(coefficients):
        bounds = degrees if case < 2 else (1,1)
        candidates,layers,cost = lift(ring,bounds,poly,2)
        raw = charts(bounds,poly)
        projected = set()
        exact = 0
        tested = 0
        for index,x in all_projective(ring,3):
            tested += 1
            if evaluate(ring,raw[index],x) != ring.zero:
                continue
            exact += 1
            projected.add((index,tuple(a % 9 for a in x)))
        assert projected <= candidates
        # A prefix owns exactly the points with these low power-basis digits.
        # Reference completion below uses no Taylor pruning.
        accepted = set()
        for index,x in candidates:
            if any(evaluate(ring,raw[index],ring.add(x,ring.scale(9,delta))) == ring.zero
                   for delta in product(range(3),repeat=ring.degree)):
                accepted.add((index,x))
        assert accepted == projected
        if case == 0:
            assert candidates == projected and cost.high_content_nodes > 0
        print(f"F9 case {case}: {tested} projective points tested at precision 3, "
              f"{exact} exact roots; {len(projected)} distinct prefixes, "
              f"candidate layers {layers}, factor calls {cost.field_polynomials}")


def nonconsecutive_control():
    # A relation up to order 2 uses the bound for three consecutive positions
    # with a zero degree allowed in the middle. The precision is 17, even
    # though only three low digits are requested.
    ring = Unramified(5,17)
    degrees,poly = fixed_square(ring,2)
    candidates,layers,cost = lift(ring,degrees,poly,3)
    x = ring.add(ring.one,ring.theta)
    assert ring.sigma(x) != ring.power(x,3)
    assert ring.conjugates(x,5)[-1] == x
    assert all(ring.valuation(ring.add(x,ring.scale(-1,ring.sigma(ring.sigma(x))))) >= 3
               for _,x in candidates)
    # Unramified fixed ring of sigma^2 has residue F9. Because 2 is a unit,
    # (x+sigma^2(x))/2 explicitly extends every fixed mod-27 prefix to a
    # fixed point at the full precision. This proves the exact prefix counts.
    assert layers == [9**k+9**(k-1) for k in range(1,4)]
    for _,x in candidates:
        y = ring.scale(pow(2,-1,ring.modulus),ring.add(x,ring.sigma(ring.sigma(x))))
        assert all((a-b) % 27 == 0 for a,b in zip(x,y,strict=True))
        assert evaluate(ring,poly,y) == ring.zero
    print(f"F81 fixed square: exact layers {layers}; {cost.field_polynomials} field "
          f"factorizations, max degree {cost.max_degree}, max branches "
          f"{cost.max_next_digits}, {cost.high_content_nodes} nodes with content > depth")


def native_control():
    ring = Unramified(4,13)
    degrees,poly = fixed_square(ring,1)
    candidates,layers,cost = lift(ring,degrees,poly,4)
    p,omega = 17,2
    # Independent physical enumeration. The known native word X-omega gives
    # the starting cap. The fixed-square equation is input-independent.
    upper = 1+omega**2
    shells = Counter()
    represented = Counter()
    for v in product(range(-isqrt(upper),isqrt(upper)+1),repeat=4):
        q = sum(a*a for a in v)
        if q == 0 or q > upper or sum(a*omega**i for i,a in enumerate(v)) % p:
            continue
        shells[q] += 1
        pair = (v[0::2],v[1::2])
        num,den = (tuple(z % ring.modulus for z in t) for t in pair)
        for index,(x,y) in enumerate(((num,den),(den,num))):
            if ring.valuation(y) or (index and not ring.valuation(x)):
                continue
            ybar = ring.sigma(y)
            denom = ring.mul(y,ybar)
            assert denom[1] == 0
            slope = ring.scale(pow(denom[0],-1,ring.modulus),ring.mul(x,ybar))
            if (index,tuple(a % 81 for a in slope)) in candidates:
                assert evaluate(ring,charts(degrees,poly)[index],slope) == ring.zero
                represented[q] += 1
            break
    assert shells == {5:8} and represented == {5:4}
    print(f"native n=4 p=17: first shell {dict(shells)}, fixed-square chart covers "
          f"{dict(represented)}; candidate layers {layers}, {cost.field_polynomials} calls")


if __name__ == "__main__":
    exhaustive_high_precision()
    nonconsecutive_control()
    native_control()
