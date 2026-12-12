"""Check all candidate labels through a certified cap with gcd(d,Q)>1."""

from fractions import Fraction
from math import gcd, isqrt


def center(value: int, modulus: int) -> int:
    return (value + modulus // 2) % modulus - modulus // 2


def check() -> None:
    # R=Z[i], F=b-i, C=fR with f=25+4i, m=1/f, H=g+F/f.
    b = 2**16
    modulus = b*b + 1
    source_index = 25**2 + 4**2
    g = 4
    real, imag = 2556, -409
    assert (25*real - 4*imag, 4*real + 25*imag) == (b, -1)
    multiplier = (g + real + b*imag) % modulus
    assert gcd(multiplier, modulus) == 1
    assert gcd(modulus, source_index) == source_index

    # If the squared score is <= cap/modulus, x=Fy has squared norm <=cap.
    cap = (g*g + 1)*source_index
    radius = isqrt(cap)
    inspected = 0
    qualifying = {}
    for x_real in range(-radius, radius + 1):
        y_limit = isqrt(cap - x_real*x_real)
        for x_imag in range(-y_limit, y_limit + 1):
            if x_real == x_imag == 0:
                continue
            inspected += 1
            label = (x_real + b*x_imag) % modulus
            # For y=x/F the real and imaginary numerators are b*l and l.
            bottom = (center(b*label, modulus), center(label, modulus))
            assert bottom == (b*x_real-x_imag, x_real+b*x_imag)
            top = tuple(center(multiplier*entry, modulus) for entry in bottom)
            numerator = sum(entry*entry for entry in (*bottom, *top))
            if numerator <= cap*modulus:
                assert label and label not in qualifying
                assert numerator == cap*modulus
                assert top == tuple(g*entry for entry in bottom)
                qualifying[label] = (x_real, x_imag)

    assert set(qualifying.values()) == {(25,4), (-4,25), (-25,-4), (4,-25)}
    assert {gcd(label, modulus) for label in qualifying} == {source_index}
    print(f"b={b}, Q={modulus}, multiplier={multiplier}")
    print(f"nonzero digit pairs through cap={inspected}, winners={len(qualifying)}")
    print(f"physical squared minimum={Fraction(cap, modulus)}")
    print(f"source squared minimum={source_index}, gcd of each winning label with Q={source_index}")


if __name__ == "__main__":
    check()
