"""Read the scalar moments of the filled graph energy, then filter its spectrum.

Run the Q=16 two-dimensional clean orthant fixture. Each scalar moment uses
free energy and the residues of only the filled rows that occur in the term.
A separate final enumeration checks the recovered spectrum and ground mass.
"""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from itertools import product
from math import comb, isqrt

from sympy import Matrix, Poly, symbols
from clean_graph_orthant import D, Q, T, branch_signs, exhaustive
from joint_orthant_state import ChildEnvelope

H = ((1,-2),(2,1))
GAUSSIAN = ((1,0),(0,1),(-1,0),(0,-1))


def trial_weight(alpha,beta):
    a,b = GAUSSIAN[alpha]
    c,d = GAUSSIAN[beta]
    return (2+a+c)**2+(b+d)**2


def signed_center(value):
    return (value+Q//2)%Q-Q//2


class EnergyMoments:
    def __init__(self, prefix=()):
        self.prefix = prefix
        self.env = ChildEnvelope(D,T)
        self.transitions = 0

    @cache
    def local_table(self, rows):
        total = Counter()
        for pivot,sign in product(range(D),(-1,1)):
            # A nonzero pivot is imposed locally, with no repeated version.
            initial = (0,0,False,0,0,0,(0,)*len(rows))
            dp = {initial:1}
            for i in range(D):
                l,r = branch_signs(i,pivot,sign)
                nxt = defaultdict(int)
                for a,b in product(range(isqrt(self.env.h)+1), repeat=2):
                    if i == pivot and not(a+b):
                        continue
                    s = l*a+r*b
                    if i<len(self.prefix) and not(self.prefix[i][0]<=s<=self.prefix[i][1]):
                        continue
                    for (L,R,nonzero,q_free,alpha,beta,res),count in dp.items():
                        if L+a*a>self.env.h or R+b*b>self.env.h:
                            continue
                        if i < len(H):
                            readings = tuple((z+H[row][i]*s)%Q for row,z in zip(rows,res))
                            state = (L+a*a,R+b*b,nonzero or s!=0,q_free+s*s,
                                     (alpha-H[0][i]*s)%4,(beta-H[1][i]*s)%4,readings)
                        else:
                            state = (L+a*a,R+b*b,nonzero,q_free,(alpha+s*(i==2))%4,
                                     (beta+s*(i==3))%4,res)
                        nxt[state] += count
                        self.transitions += 1
                dp = nxt
            for (_,_,nonzero,q_free,alpha,beta,res),count in dp.items():
                if nonzero:
                    total[q_free,res] += count*trial_weight(alpha,beta)
        return total

    @cache
    def mixed(self, i, j, k):
        exponents = (j,k)
        rows = tuple(index for index,power in enumerate(exponents) if power)
        total = 0
        for (q_free,res),num in self.local_table(rows).items():
            term = num*q_free**i
            for row,z in zip(rows,res):
                term *= signed_center(z)**(2*exponents[row])
            total += term
        return total

    @cache
    def moment(self, degree):
        result = sum(comb(degree,i)*comb(degree-i,j)*self.mixed(i,j,degree-i-j)
                     for i in range(degree+1) for j in range(degree-i+1))
        return Fraction(result,16)

    def squared_price(self, poly):
        coefs = list(reversed(poly.all_coeffs()))
        return sum(Fraction(u*v)*self.moment(i+j)
                   for i,u in enumerate(coefs) for j,v in enumerate(coefs))


def run():
    X = symbols("z")
    incumbent = (1,1)
    incumbent_error = tuple(signed_center(sum(z*t for z,t in zip(row,incumbent))) for row in H)
    assert T == sum(t*t for t in incumbent+incumbent_error) and Q*Q > 4*T
    oracle = EnergyMoments()
    Z = oracle.moment(0)
    # The cap on the attempted degree is independent of the audit.
    for k in range(1,33):
        hankel = Matrix(k+1,k+1,lambda i,j:oracle.moment(i+j))
        relations = hankel.nullspace()
        if relations:
            coeff = relations[0]
            C = Poly(sum(c*X**j for j,c in enumerate(coeff)),X).clear_denoms()[1].primitive()[1]
            break
    else:
        raise AssertionError("no certified polynomial through the degree budget")
    residual = oracle.squared_price(C)
    assert residual == 0
    labels = sorted(int(e) for e in C.ground_roots() if e.is_Integer)
    assert len(labels) == C.degree()
    # Earlier Christoffel bounds can reject an entire energy without waiting
    # for a global spectral identity, even when the root normalization is large.
    early = {}
    for degree in range(k):
        matrix = Matrix(degree+1,degree+1,lambda i,j:oracle.moment(i+j))
        inverse = matrix.inv()
        for e in range(1,T+1):
            evaluation = Matrix([e**d for d in range(degree+1)])
            upper = 1/(evaluation.T*inverse*evaluation)[0]
            if upper < 4 and e not in early:
                early[e] = degree
    print(f"first rejection degrees strictly before the global energy relation {early}")
    occupied = {}
    for energy in labels:
        if not 0 < energy <= T:
            continue
        value = C.exquo(Poly(X-energy,X)).to_field().mul_ground(1/C.diff().eval(energy))
        normalizer = oracle.squared_price(value)
        if normalizer >= 4:
            occupied[energy] = (normalizer,value)
        else:
            assert normalizer <= residual
    minimum = min(occupied)
    ground_weight,filter_poly = occupied[minimum]
    print(f"pre-audit input graph Q={Q}, incumbent {T}, high normalization {Z}, "
          f"original signed-orbit lower bound {Fraction(4,Z)}, "
          f"{oracle.transitions} local transitions")
    print(f"first Hankel relation degree {k}, highest energy moment {2*k}, "
          f"residual {residual}, integer roots {labels}, certified energies through cap "
          f"{list(occupied)}, chosen {minimum}, filtered mass {ground_weight}, "
          f"certified ground probability {Fraction(4,4+residual)}")

    # All source and spectral choices above are fixed before the reference scan.
    direct = exhaustive(oracle.env)
    levels = Counter()
    for x,num in direct.items():
        e = tuple(signed_center(sum(z*t for z,t in zip(row,x))) for row in H)
        levels[sum(t*t for t in x+e)] += Fraction(num,16)
    assert Z == sum(levels.values()) and set(labels) == set(levels)
    assert minimum == min(levels) and levels[minimum] == ground_weight
    box = range(-isqrt(T),isqrt(T)+1)
    original_low = set()
    for x in product(box, repeat=len(H)):
        if any(x):
            e = tuple(signed_center(sum(z*t for z,t in zip(row,x))) for row in H)
            cost = sum(t*t for t in x+e)
            if cost <= T:
                original_low.add(cost)
    assert original_low == set(occupied)
    for j in range(2*k+1):
        assert oracle.moment(j) == sum(weight*e**j for e,weight in levels.items())
    assert all((filter_poly.eval(e) == (1 if e==minimum else 0)) for e in levels)
    # Prefix contraction of the filtered output, independent and exact.
    child = EnergyMoments(prefix=((-4,-1),))
    restricted = child.squared_price(filter_poly)
    control = Fraction(0)
    for x,num in direct.items():
        if not -4<=x[0]<=-1:
            continue
        e = tuple(signed_center(sum(z*t for z,t in zip(row,x))) for row in H)
        if sum(t*t for t in x+e)==minimum:
            control += Fraction(num,16)
    assert restricted==control
    print(f"all unfiltered moments and integer energy masses verified independently, "
          f"filtered prefix weight {restricted}/{ground_weight}")


if __name__ == "__main__":
    run()
