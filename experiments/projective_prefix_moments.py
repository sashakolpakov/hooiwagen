"""Recover attained next projective digits using unconditioned terminal moments.

Run python3 experiments/projective_prefix_moments.py (requires python-flint).
The small window is a controlled table of Gaussian pairs. The terminal oracle
explicitly builds its homogeneous moment rows, changes the generators by
invertible row additions, and answers linear queries. This tests the readout;
the cost of producing terminal modules for a large window remains separate.
"""

from dataclasses import dataclass
from random import Random

from flint import fmpz_mat, fmpz_mod_poly_ctx, fq_default_poly_ctx


ZERO = (0, 0)
ONE = (1, 0)
FIELD_POLYS = fq_default_poly_ctx(modulus=fmpz_mod_poly_ctx(3)([1, 0, 1]), var="i")
FIELD = FIELD_POLYS.base_field()


def plus(x, y, q):
    return ((x[0]+y[0]) % q, (x[1]+y[1]) % q)


def times(x, y, q):
    return ((x[0]*y[0]-x[1]*y[1]) % q, (x[0]*y[1]+x[1]*y[0]) % q)


def reduce_pair(x, q):
    return tuple(c % q for c in x)


def inverse_unit(x, q):
    a,b = x
    inv = pow(a*a+b*b,-1,q)
    return (a*inv % q,-b*inv % q)


def extend_prefix(prefix, digit, depth):
    return tuple(a+3**depth*b for a,b in zip(prefix,digit,strict=True))


def multiply_factor(coefficients, beta, q):
    """Multiply homogeneous coefficients (indexed by the u exponent) by u-beta*v."""
    result = [ZERO]*(len(coefficients)+1)
    neg = (-beta[0],-beta[1])
    for j,c in enumerate(coefficients):
        result[j] = plus(result[j],times(neg,c,q),q)
        result[j+1] = plus(result[j+1],c,q)
    return result


@dataclass
class Charges:
    queries: int = 0
    raw_moments: int = 0
    max_degree: int = 0
    max_precision: int = 0


class TerminalModule:
    def __init__(self, records):
        self.records = records
        self.charges = Charges()

    def project(self, degree, precision, probes):
        q = 3**precision
        self.charges.queries += 1
        self.charges.raw_moments += len(self.records)*(degree+1)
        self.charges.max_degree = max(self.charges.max_degree,degree)
        self.charges.max_precision = max(self.charges.max_precision,precision)
        rows = []
        for u,v in self.records:
            up = [ONE]
            vp = [ONE]
            for _ in range(degree):
                up.append(times(up[-1],u,q))
                vp.append(times(vp[-1],v,q))
            rows.append([times(up[j],vp[degree-j],q) for j in range(degree+1)])
        # Two unimodular changes of raw terminal generators. Projecting these
        # rows cannot select or count an original record.
        for order in (range(1,len(rows)), range(len(rows)-2,-1,-1)):
            for i in order:
                neighbor = i-1 if order.step == 1 else i+1
                rows[i] = [plus(x,y,q) for x,y in zip(rows[i],rows[neighbor],strict=True)]
        projected = []
        for row in rows:
            image = []
            for probe in probes:
                value = ZERO
                for a,b in zip(probe,row):
                    value = plus(value,times(a,b,q),q)
                image.extend(value)
            projected.append(image)
        dimension = 2*len(probes)
        projected += [[q*int(i==j) for j in range(dimension)] for i in range(dimension)]
        basis = fmpz_mat(projected).hnf().tolist()
        return [[(int(v[2*i]),int(v[2*i+1])) for i in range(len(probes))]
                for v in basis if any(v)]


def annihilators(rows, width):
    """Right nullspace over F9, where rows are the divided HNF generators."""
    pivots = []
    for col in range(width):
        rank = len(pivots)
        idx = next((j for j in range(rank,len(rows)) if not rows[j][col].is_zero()),None)
        if idx is None:
            continue
        rows[rank],rows[idx] = rows[idx],rows[rank]
        rows[rank] = [v/rows[rank][col] for v in rows[rank]]
        for j, row in enumerate(rows):
            if j != rank and not row[col].is_zero():
                rows[j] = [v-row[col]*w for v,w in zip(row,rows[rank],strict=True)]
        pivots.append(col)
    for free in set(range(width))-set(pivots):
        relation = [FIELD(0)]*width
        relation[free] = FIELD(1)
        for j,col in enumerate(pivots):
            relation[col] = -rows[j][free]
        yield FIELD_POLYS(relation)


def next_digits(oracle, alpha, siblings, cap):
    depth = len(siblings)
    multiplicities = [0]*depth
    for h in reversed(range(depth)):
        lost = sum((j-h)*len(siblings[j])*multiplicities[j] for j in range(h+1,depth))
        multiplicities[h] = 1+depth*cap+lost
    weight = sum(j*len(group)*m for j,(group,m) in
                 enumerate(zip(siblings,multiplicities,strict=True)))
    precision = 1+weight+depth*cap
    q = 3**precision
    common = [ONE]
    for group,m in zip(siblings,multiplicities,strict=True):
        for beta in group:
            for _ in range(m):
                common = multiply_factor(common,beta,q)
    # Multiplication by v^precision raises total degree only. In a homogeneous
    # coefficient vector v factors append high-end zero coefficients.
    degree = len(common)-1+precision+cap
    probes = []
    for i in range(cap+1):
        probes.append(common)
        common = multiply_factor(common,alpha,q)
    terminal = oracle.project(degree,precision,probes)
    divided = []
    for row in terminal:
        values = []
        for i,(a,b) in enumerate(row):
            factor = 3**(weight+depth*i)
            assert a % factor == 0 and b % factor == 0
            values.append(FIELD([a//factor % 3,b//factor % 3]))
        divided.append(values)
    relations = list(annihilators(divided,cap+1))
    if not relations:
        return None
    gcd = relations[0]
    for relation in relations[1:]:
        gcd = gcd.gcd(relation)
    roots = {tuple(map(int,r.to_list())) for r,_ in gcd.roots()}
    assert len(roots) == gcd.degree() == cap+1-len(relations)
    return roots


def fixture(precision, seed):
    # There are two root digits, siblings on a deep path, and a root whose
    # three next digits deliberately overflow the cap-two control.
    a,b,c,d,e,f = (1,0),(0,1),(2,1),(1,1),(2,2),(0,2)
    paths = [(a,b,d,a),(a,b,d,c),(a,b,e,f),(a,c,f,e),
             (f,a,d,b),(f,b,c,e),(f,d,e,a)]
    rng = Random(seed)
    q = 3**precision
    records = []
    for index,path in enumerate(paths):
        slope = ZERO
        for j,digit in enumerate(path):
            slope = extend_prefix(slope,digit,j)
        for offset in (1,2):
            v = (1+3*index,1+offset)
            records.append((times(v,slope,q),reduce_pair(v,q)))
    records += [((2,1),(3,6)),((1,0),ZERO),((6,3),(3,3))]
    # Independent arbitrary high coefficients of both u and v. They need not
    # satisfy any relation above the four physical digits.
    return [tuple(tuple(c+q*rng.randrange(-500,501) for c in z) for z in pair)
            for pair in records]


def verify(records, significant, cap):
    oracle = TerminalModule(records)
    q = 3**significant
    truth = {times(u,inverse_unit(v,q),q) for u,v in records if reduce_pair(v,3) != ZERO}
    stack = [(ZERO,[])]
    leaves,overflow = set(),set()
    while stack:
        alpha,siblings = stack.pop()
        depth = len(siblings)
        if depth == significant:
            leaves.add(alpha)
            continue
        digits = next_digits(oracle,alpha,siblings,cap)
        wanted = {tuple((v//3**depth)%3 for v in slope) for slope in truth
                  if reduce_pair(slope,3**depth) == alpha}
        if len(wanted)>cap:
            assert digits is None
            overflow.add((depth,alpha))
            continue
        assert digits == wanted
        refined = {extend_prefix(alpha,v,depth) for v in digits}
        stack.extend((child,siblings+[refined-{child}]) for child in refined)
    covered = leaves | {v for v in truth if any(reduce_pair(v,3**j)==a for j,a in overflow)}
    assert covered == truth
    if cap == 3:
        assert leaves == truth and not overflow
    return (frozenset(leaves),frozenset(overflow)),oracle.charges


def main():
    for cap in (2,3):
        signature = None
        for seed in (3,53,127):
            records = fixture(4,seed)
            result,charges = verify(records,4,cap)
            if signature is not None:
                assert signature == result
            signature = result
        print(f"K={cap}: three higher lifts x {len(records)} records; "
              f"{len(result[0])} singleton slope leaves, {len(result[1])} overflow prefixes; "
              f"per lift {charges.queries} HNF queries, {charges.raw_moments} raw moments, "
              f"max homogeneous degree {charges.max_degree}, max 3-adic precision {charges.max_precision}")


if __name__ == "__main__":
    main()
