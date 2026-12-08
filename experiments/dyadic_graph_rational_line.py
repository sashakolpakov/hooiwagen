"""Finite exact check of coefficientwise continued fractions for two public graphs."""
import json
import math
from fractions import Fraction

from sympy import Matrix, symbols, resultant
from sympy.matrices.normalforms import hermite_normal_form


def mul(a, b):
    n = len(a)
    c = [0]*n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[(i+j)%n] += (1 if i+j<n else -1)*x*y
    return c


def squared_length(a):
    return sum(x*x for x in a)


def reconstruct(H, Q):
    approx = [Fraction(v,Q).limit_denominator(math.isqrt(Q)) for v in H]
    slope = [h-Q*u for h,u in zip(H,approx)]
    return approx,slope


def trial(label, U, key_first, first_basis):
    n, a, Q = 4, 4096, 2**160
    U = list(map(Fraction,U))
    # Round to nearest element of the prescribed parity, then take a public residue.
    A = []
    for i,u in enumerate(U):
        parity = int(i==0)
        k = math.floor((Q*u-parity)/2+Fraction(1,2))
        A.append(2*k+parity)
    H = [(v+a*(i==0))%Q for i,v in enumerate(A)]
    approx,slope = reconstruct(H,Q)
    assert all((v-w).denominator==1 for v,w in zip(approx,U))
    second = mul(slope,key_first)
    assert all(c.denominator==1 for c in second)
    L2 = squared_length(key_first)+squared_length(second)
    assert 4*L2**n<Q
    assert all((v-e)%Q==0 for v,e in zip(mul(H,key_first),second))
    # The fixture supplies a closed-form basis for its first-coordinate ideal.
    frame = []
    for x in first_basis:
        e = mul(slope,x)
        assert all(c.denominator==1 for c in e)
        assert all((v-w)%Q==0 for v,w in zip(mul(H,x),e))
        frame.append(x+[int(c) for c in e])
    F = Matrix(frame).T
    index = abs(F[:4,:].det())
    # Compute the exact order of the image of U modulo the common denominator.
    b = math.lcm(*(u.denominator for u in approx))
    images = Matrix.hstack(*(Matrix([int(b*t) for t in mul(approx,[int(i==j) for i in range(4)])])
                             for j in range(4)))
    image_lattice = hermite_normal_form(images.row_join(b*Matrix.eye(4)))
    assert index==b**4/abs(image_lattice.det())
    assert (F.T*F).det()<Q**n
    return {"name":label,"public_coefficients":H,"Q_bits":Q.bit_length(),
            "common_denominator":b,"ideal_index":int(index),"key_squared_length":int(L2),
            "line_gram_determinant":int((F.T*F).det())}


def main():
    odd=[Fraction(k,17) for k in (1,9,13,15)]
    P=[[17,0,0,0],[-2,1,0,0],[-4,0,1,0],[-8,0,0,1]]
    two=[Fraction(1,2),0,0,0]
    vals=[trial("split-17",odd,P[1],P),
          trial("rational-one-half",two,[2,0,0,0],
                [[2*int(i==j) for i in range(4)] for j in range(4)])]
    X=symbols("X")
    norm=int(resultant(X**3-X+1,X**64+1,X))
    assert norm==65456257
    print(json.dumps({"graphs":vals,"degree64_cofactor":norm},indent=2))


if __name__=="__main__":
    main()
