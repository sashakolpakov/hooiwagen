"""Lift native coefficients, project in one variable, and decode physical bits.

The readout uses independent graded half-word lists, never their Cartesian
product. The final Cartesian enumeration is a separate tiny reference audit.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt
from random import Random

from flint import fq_default_ctx, fq_default_poly_ctx


P, N, OMEGA, CAP = 17, 4, 2, 8
FIELD = fq_default_ctx(P,2,"b")
POLY = fq_default_poly_ctx(FIELD)
RADIUS = isqrt(CAP)
WIDTH = (2*RADIUS).bit_length()
WORK = Counter()


@lru_cache(None)
def half_words(grade):
    r = isqrt(grade)
    return [v for v in product(range(-r,r+1),repeat=2) if sum(d*d for d in v)==grade]


def grades(energy, weights, pin):
    left, right = [], []
    for positions, halves in (((0,2),left),((1,3),right)):
        for grade in range(energy+1):
            exponents = []
            for v in half_words(grade):
                if pin is not None and pin[0] in positions:
                    digit = v[positions.index(pin[0])]
                    if not ((digit+RADIUS) >> pin[1] & 1):
                        continue
                exponents.append(sum(d*weights[j] for j,d in zip(positions,v)))
            halves.append(exponents)
    return [(a,right[energy-i]) for i,a in enumerate(left) if a and right[energy-i]]


@lru_cache(None)
def powers_mod_p(raw):
    return tuple(pow(raw,k,P) for k in range(P))


def half_jets(x, exponents):
    jets = [FIELD.zero()]*P
    for raw in exponents:
        value = x**raw
        for j,scalar in enumerate(powers_mod_p(raw % P)):
            jets[j] += scalar*value
    WORK["half monomial evaluations"] += len(exponents)
    return jets


def projected_value(x, splits):
    # For nonzero d in Fp, d^(p−1)=1. Binomial(p−1,j)=(-1)^j mod p.
    # Thus (1−D^(p−1))F selects the native class for D=X*d/dX.
    value = FIELD.zero()
    for left,right in splits:
        a,b = half_jets(x,left), half_jets(x,right)
        value += a[0]*b[0]
        for j in range(P):
            term = a[j]*b[P-1-j]
            value += term if j % 2 else -term
    WORK["projected point evaluations"] += 1
    return value


@lru_cache(None)
def interpolation_plan(count):
    assert count < P**2
    x = [FIELD([j%P,j//P]) for j in range(1,count+1)]
    z = [t**P for t in x]
    denominator = [[(z[i]-z[i-k]).inverse() for i in range(k,count)]
                   for k in range(1,count)]
    return x,z,denominator


def coefficients(energy, weights, pin=None):
    # For score p*c, Cauchy gives |c|<=floor(sqrt(energy*sum(h_i^2))/p).
    h = isqrt(energy*sum(a*a for a in weights))//P
    x,z,denominator = interpolation_plan(2*h+1)
    splits = grades(energy,weights,pin)
    data = [y**h * projected_value(t,splits) for t,y in zip(x,z)]
    for k,normalizers in enumerate(denominator,1):
        for i in reversed(range(k,len(data))):
            data[i] = (data[i]-data[i-1])*normalizers[i-k]
    polynomial = POLY.zero()
    for node,value in reversed(list(zip(z,data))):
        polynomial = polynomial*POLY([-node,1])+POLY([value])
    result = {}
    for i,a in enumerate(polynomial.coeffs()):
        scalar = int(a)
        assert FIELD(scalar) == a
        if scalar:
            result[i-h] = scalar
    WORK["interpolated Laurent polynomials"] += 1
    return result


def packed_carry_polynomial(energy, weights):
    """Price the unmarked block and all bit blocks in one projected polynomial."""
    field = fq_default_ctx(P,4,"b")
    length = 2880  # Smooth divisor of 17^4-1, for this input.
    h = isqrt(energy*sum(a*a for a in weights))//P
    stride = 2*h+1
    block_count = 1 + N*WIDTH
    assert stride*block_count <= length and (P**4-1)%length == 0
    for a in range(P):
        root = (field.gen()+a)**((P**4-1)//length)
        if all(root**(length//r) != field.one() for r in (2,3,5)):
            break
    else:
        raise AssertionError("no tested primitive root")
    powers = [field.one()]
    for i in range(1,length):
        powers.append(powers[-1]*root)
    assert powers[-1]*root == field.one()

    def child(positions, grade):
        result = []
        for digits in half_words(grade):
            raw = sum(weights[i]*v for i,v in zip(positions,digits))
            shifted = [raw + P*stride*(1+i*WIDTH+b)
                       for i,v in zip(positions,digits) for b in range(WIDTH)
                       if (v+RADIUS) >> b & 1]
            result.append((raw,shifted))
        return result

    pairs = [(child((0,2),g),child((1,3),energy-g)) for g in range(energy+1)]
    pairs = [(a,b) for a,b in pairs if a and b]
    # On a product the native Euler projector has kernel
    # 1-(r+s)^(p-1), which is 1 exactly when r+s=0. Collect equal
    # eigenvalues within each separate child before multiplying. Frobenius
    # shifts preserve each eigenvalue, so no bit-conditioned join is needed.
    def amplitudes(records, j):
        result = {}
        for raw,shifted in records:
            base,marked = result.get(raw%P,(field.zero(),field.zero()))
            base += powers[(j*raw)%length]
            for exponent in shifted:
                marked += powers[(j*exponent)%length]
            result[raw%P] = base,marked
        return result

    values = []
    for j in range(length):
        packed = field.zero()
        for a,b in pairs:
            left,right = amplitudes(a,j),amplitudes(b,j)
            for r,(base,marked) in left.items():
                if -r%P in right:
                    other,other_marked = right[-r%P]
                    packed += (base+marked)*other + base*other_marked
        values.append(packed*powers[(j*P*h)%length])

    def transform(data, exponent):
        n = len(data)
        if n == 1:
            return data
        radix = next(r for r in (2,3,5) if n%r == 0)
        m = n//radix
        pieces = [transform(data[u::radix],exponent*radix) for u in range(radix)]
        result = []
        for t in range(n):
            value = pieces[0][t%m]
            for u in range(1,radix):
                value += pieces[u][t%m]*powers[(exponent*t*u)%length]
            result.append(value)
        return result

    # The samples are ordered at z=X^p. Divide the inverse DFT by its length.
    norm = field(length % P).inverse()
    coefficients = [int(x*norm) for x in transform(values,-P)]
    assert not any(coefficients[block_count*stride:])
    # Forward evaluations independently check the sign of the transform and
    # block placement. Only the full polynomial is available to this readout.
    for j in (0,1,13,length-1):
        back = sum((field(c)*powers[(j*P*k)%length]
                    for k,c in enumerate(coefficients) if c),field.zero())
        assert back == values[j]
    base = {k-h:c for k,c in enumerate(coefficients[:stride]) if c}
    decoded = []
    for carry,multiplicity in sorted(base.items()):
        if multiplicity != 1:
            continue
        bits = [[coefficients[(1+i*WIDTH+b)*stride+h+carry] for b in range(WIDTH)]
                for i in range(N)]
        if any(v not in (0,1) for digit in bits for v in digit):
            continue
        v = tuple(sum(bit << b for b,bit in enumerate(digit))-RADIUS for digit in bits)
        if verify(v,energy,carry,weights):
            decoded.append((energy,carry,v))
    half_evaluations = length*sum(len(a)+len(b) for a,b in pairs)
    shifted_evaluations = length*sum(len(shifts) for a,b in pairs for _,shifts in a+b)
    joined_bins = length*sum(len({r%P for r,_ in a} & {-r%P for r,_ in b}) for a,b in pairs)
    print("one packed polynomial, blocks/stride/grid/field degree",block_count,stride,length,4,
          "base/shifted half terms",half_evaluations,shifted_evaluations,
          "complementary eigenvalue bin products",joined_bins,
          "inverse FFT twiddle multiplications",length*(6*(2-1)+2*(3-1)+(5-1)),
          "decoded carries",len(decoded))
    return base,decoded


def verify(word, energy, carry, weights):
    return (sum(a*a for a in word)==energy and
            sum(a*pow(OMEGA,i,P) for i,a in enumerate(word))%P==0 and
            sum(a*b for a,b in zip(word,weights))==P*carry)


def main():
    assert pow(OMEGA,N,P)==P-1
    rng = Random(0)
    isolation_range = 2*N*(2*RADIUS)
    tags = [rng.randint(1,isolation_range) for _ in range(N)]
    weights = [pow(OMEGA,i,P)+P*t for i,t in enumerate(tags)]
    seen, recovered = {}, None
    for energy in range(1,CAP+1):
        shell = coefficients(energy,weights)
        seen[energy] = shell
        if 1 in shell.values():
            packed_base,packed_words = packed_carry_polynomial(energy,weights)
            assert packed_base == shell
            if packed_words:
                recovered = min(packed_words)
                break
    assert recovered
    energy,carry,word = recovered
    # An independent per-mask interpolation after the packed readout.
    bits = [[coefficients(energy,weights,(j,b)).get(carry,0) for b in range(WIDTH)]
            for j in range(N)]
    assert all(v in (0,1) for digit in bits for v in digit)
    separate_word = tuple(sum(v << i for i,v in enumerate(digit))-RADIUS for digit in bits)
    assert separate_word == word
    # Independent full physical reference; no input to projection or selection.
    reference = Counter()
    native = []
    checked = 0
    for v in product(range(-RADIUS,RADIUS+1),repeat=N):
        checked += 1
        e = sum(a*a for a in v)
        raw = sum(a*b for a,b in zip(v,weights))
        if 0<e<=energy and raw%P==0:
            reference[e,raw//P] += 1
            native.append((e,raw//P,v))
    assert all(shell=={c:m%P for (e,c),m in reference.items() if e==g and m%P}
               for g,shell in seen.items())
    assert set(packed_words) == {item for item in native if item[0]==energy}
    assert min(native)==recovered
    assert reference[energy,carry]==1
    print("input n,p,omega,cap",N,P,OMEGA,CAP,"seed",0,"tag range",isolation_range,
          "tags",tags,"lifted coefficients",weights)
    print("recovered energy, smallest carry, signed word",recovered)
    print("counts by raw native carry",seen,"independent comparison bit queries",N*WIDTH)
    print("work",dict(WORK),"largest interpolation grid",2*(
        isqrt(energy*sum(a*a for a in weights))//P)+1,"reference box",checked)


if __name__ == "__main__":
    main()
