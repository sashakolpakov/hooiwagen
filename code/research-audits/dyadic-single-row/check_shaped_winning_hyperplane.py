"""Exact plane, quotient and ambient SVP check for the shaped bidiagonal frame."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import lcm

from flint import fmpz
from sympy import Matrix

from check_smaller_prime_metric_recovery import axes, exact_first_shell, lll_rows, ring_product


def add(left, right):
    return [a+b for a,b in zip(left,right,strict=True)]


def native_basis(prime, root, row):
    dimension = 4*len(row)
    generator = [a*pow(root,j,prime) % prime for a in row for j in range(4)]
    return lll_rows(axes(dimension,prime)+[generator])


def public_coefficient(q):
    # alpha=3+(zeta+bar zeta), H0=3/sqrt(7), omega=1-(zeta+bar zeta)/7.
    # q^(2/N) = q^(1/4); fourth powers make the dyadic comparison integral.
    p = 1
    while (2*p)**24 * (8*2**14)**4 * 49 <= 3**4*q:
        p *= 2
    with localcontext() as context:
        context.prec = 90
        root_two = Decimal(2).sqrt()
        plus = (1-root_two/7).sqrt()
        minus = (1+root_two/7).sqrt()
        constant = round(p*(plus+minus)/2)
        cosine = round(p*(plus-minus)/(2*root_two))
    return p,[constant,cosine,0,-cosine]


def quotient_minimum(b):
    b_squared = ring_product(b,b)
    denominator = add(add([1,0,0,0],b_squared),ring_product(b_squared,b_squared))
    multiplication = Matrix([ring_product(e,denominator) for e in axes(4,1)])
    inverse = multiplication.inv()
    scale = lcm(*(int(entry.q) for entry in inverse))
    lifts = []
    for row in inverse.tolist():
        j = [int(entry*scale) for entry in row]
        lifts.append(j+[-z for z in ring_product(b,j)]+ring_product(b_squared,j))
    grade, shell = exact_first_shell(lll_rows(lifts))
    assert len(next(iter(shell))) == 12
    return Fraction(grade,scale**2)


def main():
    k = next(v for v in range(2**32,2**32+4000,2) if fmpz(v**8+1).is_prime())
    q = k**8+1
    root = k*k % q
    pole = pow(root,-1,q)
    p,b = public_coefficient(q)
    b_residue = sum(z*pow(pole,j,q) for j,z in enumerate(b)) % q
    row = (b_residue,(1+b_residue*k) % q,k)
    assert (row[0]-b_residue*row[1]+b_residue**2*row[2]) % q == 0

    # Recover the parameter lattice by the integral left inverse of the frame.
    lower_row = ((row[1]-b_residue*row[2]) % q,row[2])
    section = []
    for word in native_basis(q,root,lower_row):
        u,v = word[:4],word[4:]
        section.append(ring_product(b,u)+add(u,ring_product(b,v))+v)
    grade, shell = exact_first_shell(lll_rows(section))
    minimum = Fraction(grade,q*q)
    outside = quotient_minimum(b)
    # Compare to U=16 N P^2 q^(-1/4) by exact fourth powers.
    assert minimum**4*q < (16*8*p*p)**4 < outside**4*q

    actual = exact_first_shell(native_basis(q,root,row))
    assert actual == (grade,shell) and len(shell) == 8
    print(f"Offset {k}, {q.bit_length()}-bit prime, dyadic scale {p}, coefficient {b}")
    print(f"Quotient minimum {outside}; all eight original minimizers verified on the plane")


if __name__ == "__main__":
    main()
