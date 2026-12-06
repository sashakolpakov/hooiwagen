"""Compile a rational SPD Gram threshold to a single integer additive target.

The finite menus and score bit lengths are polynomial in the binary input.
The tree uses budget and grades zero. Its resource condition is the knot cap
for the resulting score profiles; the reduction supplies no uniform such cap.

After clearing denominators, let m be the sum of the bit lengths of 2R_i,
where R_i=floor(sqrt(B*(G^-1)_ii)). The inverse entries are ratios of minors
of the integer Gram. Hadamard's inequality bounds their bit lengths by
O(n(log n + max coefficient bit length)). There are at most m(m-1)/2 pairs
and 1+m+#pairs+bit_length(B) leaves; every score needs at most 4*#pairs
additional consistency bits beyond the bit length of the low score bound.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, lcm

from native_exterior_tree import KnotCap, Tree


def inverse_diagonal(gram):
    """Exact positive pivots certify positive definiteness of the symmetric matrix."""
    n = len(gram)
    a = [[Fraction(t) for t in row] + [Fraction(i == j) for j in range(n)]
         for i, row in enumerate(gram)]
    for i in range(n):
        pivot = a[i][i]
        if pivot <= 0:
            raise ValueError("Gram matrix must be positive definite")
        a[i] = [x/pivot for x in a[i]]
        for j in range(n):
            if i != j and a[j][i]:
                scale = a[j][i]
                a[j] = [y-scale*z for y,z in zip(a[j],a[i])]
    return [a[i][n+i] for i in range(n)]


def energy(gram, x):
    return sum(xi*xj*g for xi,row in zip(x,gram) for xj,g in zip(x,row))


@dataclass
class Compiled:
    gram: tuple
    budget: int
    denominator: int
    bounds: tuple
    bits: tuple
    pairs: tuple
    slack_bits: int
    separation: int
    menus: list

    def encode(self, x):
        """Unique leaf choices for an affordable integer vector, including zero."""
        if (len(x) != len(self.bounds) or any(not isinstance(z,int) or abs(z)>r
                                              for z,r in zip(x,self.bounds))):
            raise ValueError("integer vector outside coordinate bounds")
        slack = self.budget-energy(self.gram,x)
        if slack < 0:
            raise ValueError("over threshold")
        primary = tuple(int(bool((x[i]+self.bounds[i]) & h)) for i,h in self.bits)
        copies = tuple(2*primary[t]+primary[s] for t,s,_ in self.pairs)
        tail = tuple((slack>>j)&1 for j in range(self.slack_bits))
        return (0,)+primary+copies+tail

    def decode(self, choices):
        if len(choices) != len(self.menus):
            raise ValueError("incorrect number of leaf choices")
        if any(not isinstance(d,int) or not 0<=d<len(menu) for d,menu in zip(choices,self.menus)):
            raise ValueError("invalid leaf digit")
        if sum(menu[d][0] for d,menu in zip(choices,self.menus)) != self.budget:
            raise ValueError("leaf choices miss the additive target")
        primary = choices[1:1+len(self.bits)]
        x = [-radius for radius in self.bounds]
        for b,(i,h) in zip(primary,self.bits):
            assert b in (0,1)
            x[i] += h*b
        position = 1+len(self.bits)
        for copy,(i,j,_) in zip(choices[position:],self.pairs):
            assert divmod(copy,2) == (primary[i],primary[j])
        position += len(self.pairs)
        slack = sum(bit << j for j,bit in enumerate(choices[position:]))
        assert len(choices)-position == self.slack_bits
        assert 0 <= energy(self.gram,x) == self.budget-slack <= self.budget
        return tuple(x)


def compile_gram(gram, threshold):
    gram = tuple(tuple(Fraction(c) for c in row) for row in gram)
    n = len(gram)
    if n == 0 or any(len(row) != n for row in gram):
        raise ValueError("Gram matrix must be nonempty and square")
    if any(gram[i][j] != gram[j][i] for i in range(n) for j in range(i)):
        raise ValueError("Gram matrix must be symmetric")
    threshold = Fraction(threshold)
    if threshold < 0:
        raise ValueError("nonnegative threshold required")
    denom = lcm(threshold.denominator, *(g.denominator for row in gram for g in row))
    G = tuple(tuple(int(g*denom) for g in row) for row in gram)
    B = int(denom*threshold)
    # |xi|^2 <= B (G^-1)_ii. Gauss-Jordan intermediates have polynomial
    # bit lengths by the minor bounds, including on rational input after clearing.
    squared_bounds = [B*inv for inv in inverse_diagonal(G)]
    bounds = tuple(isqrt(v.numerator//v.denominator) for v in squared_bounds)
    offset = tuple(-v for v in bounds)
    bits = tuple((i,1<<j) for i,v in enumerate(bounds) for j in range((2*v).bit_length()))
    const = energy(G,offset)
    slopes = tuple(sum(g*t for g,t in zip(row,offset)) for row in G)
    linear = [2*h*slopes[i] + h*h*G[i][i] for i,h in bits]
    pairs = []
    for s,(i,h) in enumerate(bits):
        for t in range(s):
            j,k = bits[t]
            coeff = 2*G[i][j]*h*k
            if coeff:
                pairs.append((t,s,coeff))
    slack_bits = B.bit_length()
    max_slack = (1<<slack_bits)-1
    sep = 1+abs(const-B)+sum(map(abs,linear))+sum(abs(c) for _,_,c in pairs)+max_slack

    # Each nonzero pair has two checks d=u-b_t and d=v-b_s, with d in {-1,0,1}.
    # |qcopy+slack-B|<sep; if the packed target is attained, this part vanishes.
    # Then successively reducing the remaining sum of d_j*4^j mod 4 forces each d_j=0.
    unary = linear.copy()
    copies = []
    for j,(t,s,c) in enumerate(pairs):
        left = sep << (4*j)
        right = 4*left
        unary[t] -= left
        unary[s] -= right
        copies.append([(left*u+right*v+c*u*v,0,2*u+v) for u in (0,1) for v in (0,1)])
    menus = [[(const,0,0)]]
    menus.extend([(0,0,0),(a,0,1)] for a in unary)
    menus.extend(copies)
    menus.extend([(0,0,0),(1<<j,0,1)] for j in range(slack_bits))
    return Compiled(G,B,denom,bounds,bits,tuple(pairs),slack_bits,sep,menus)


class GramCount:
    """Exact nonzero count and rank selection on a completed tree."""
    def __init__(self, program, **options):
        self.program = program
        self.tree = Tree.from_leaves(program.menus,0,program.budget,**options)
        self.nonzero_count = self.tree.count()-1
        assert self.nonzero_count >= 0

    def word(self, rank=0):
        if rank == 0 and not self.nonzero_count:
            return None
        if not 0 <= rank < self.nonzero_count:
            raise IndexError("rank outside nonzero count")
        word = self.program.decode(self.tree.word(rank))
        if not any(word):
            # Replace the zero's position with the last vector, if zero was
            # inside the queried prefix of the full rank ordering.
            word = self.program.decode(self.tree.word(self.nonzero_count))
        assert any(word)
        return word


def audit():
    from itertools import product
    from random import Random

    rng = Random(495)
    for j in range(30):
        menus = [[(rng.randrange(-2,3),rng.randrange(3),2*d-1)
                  for d in range(rng.randrange(1,5))] for _ in range(rng.randrange(1,6))]
        budget,target = rng.randrange(5),rng.randrange(-3,4)
        if j == 0:
            menus,budget,target = [[(-2,1,0),(-2,1,1)],[(3,2,-1),(3,2,1)]],3,1
        actual = {tuple(d for _,_,d in c) for c in product(*menus)
                  if sum(s for s,_,_ in c)==target and sum(g for _,g,_ in c)==budget}
        t = Tree.from_leaves(menus,budget,target,degree=0,cap=128)
        assert t.count()==len(actual) and {t.word(r) for r in range(t.count())}==actual

    G = ((2,1),(1,2))
    program = compile_gram(G,2)
    assert program.bounds == (1,1) and all(
        grade==0 for menu in program.menus for _,grade,_ in menu)
    x_ball = {x for x in product(range(-3,4),repeat=2) if energy(G,x)<=2}
    # Check every local-assignment combination, including every inconsistent copy.
    expected = {program.encode(x) for x in x_ball}
    actual = {tuple(d for _,_,d in choices) for choices in product(*program.menus)
              if sum(s for s,_,_ in choices)==program.budget}
    assert expected == actual and len(expected)==len(x_ball)
    assert {program.decode(d) for d in actual}==x_ball

    result = GramCount(program,degree=0,cap=512)
    assert result.nonzero_count==6 and result.tree.count()==len(x_ball)
    assert {result.word(j) for j in range(result.nonzero_count)}==x_ball-{(0,0)}
    print("G=((2,1),(1,2)), B=2:",result.nonzero_count,"nonzero words;",
          "all",len(actual),"full lifts unique among",
          (2**len(program.bits))*(4**len(program.pairs))*
          2**program.slack_bits,"leaf assignments;",len(program.menus),"grade-zero leaves")

    # A common denominator exactly clears both the rational metric and threshold.
    fractional = compile_gram(((Fraction(1,2),Fraction(1,6)),
                               (Fraction(1,6),Fraction(7,3))),Fraction(3,4))
    solved = GramCount(fractional,degree=0,cap=64)
    assert solved.nonzero_count==2 and {solved.word(j) for j in range(2)}=={(-1,0),(1,0)}
    origin = GramCount(compile_gram(G,0),degree=0,cap=1)
    assert origin.tree.count()==1 and origin.nonzero_count==0 and origin.word() is None
    try:
        GramCount(program,degree=0,cap=0)
    except KnotCap:
        pass
    else:
        raise AssertionError("a zero knot cap cannot resolve the nonempty target")

    # q=M(x+y)^2+x^2+y^2 <= 2 forces x+y=0, giving two nonzero vectors.
    M = 1<<180
    high = compile_gram(((M+1,M),(M,M+1)),2)
    priced = GramCount(high,degree=0,cap=512)
    assert priced.nonzero_count==2 and priced.tree.stats["max_grid"].bit_length()>=180
    for x in ((1,-1),(-1,1),(0,0)):
        choices=high.encode(x)
        assert sum(menu[d][0] for d,menu in zip(choices,high.menus))==high.budget
        assert high.decode(choices)==x
    max_bits=max(abs(score).bit_length() for menu in high.menus for score,_,_ in menu)
    print("181-bit non-diagonal Gram: exact full count",priced.tree.count(),
          "including zero;",max_bits,"score bits,",priced.tree.stats["max_grid"].bit_length(),
          "grid-size bits,",priced.tree.stats["max_knots"],"maximum knots")

    large_B = compile_gram(((1<<256,),),1<<256)
    assert len(large_B.bits)==2 and large_B.slack_bits==257 and len(large_B.menus)==261
    assert all(g==0 for menu in large_B.menus for _,g,_ in menu)
    for x in ((-1,),(0,),(1,)):
        assert large_B.decode(large_B.encode(x))==x
    print("B=2^256 compiler/round trips:",len(large_B.menus),"leaves,",large_B.slack_bits,
          "binary slack digits; all energy grades zero")
    print("30 finite-menu comparisons, rational threshold, zero exclusion, and cap controls passed")


if __name__=="__main__":
    audit()
