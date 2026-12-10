# Reflection denominators on a split-prime neighbor of the cube

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge4\), with its power basis, the ordinary dot product and \(q(z)=\|z\|_2^2\). Let \(P=(p,\zeta-a)\) be a degree-one prime at a completely split odd prime \(p\), and put \(I=P/\bar P\). The written \(I\) is already a Kneser \(p\)-neighbor of \(R=\mathbb Z^n\). Their intersection is \(P\), of index \(p\) in each. Write \(\ell=pI\bmod pR\). This is a line, its polar hyperplane is \(P\bmod pR\) by integrality of \(I\), and its full inverse image in \(R\) is the ideal \(p/\bar P\). Thus every nonzero integral lift \(v\) of a member of \(\ell\) satisfies \(q(v)\ge p^{2-2/n}\) by the field norm and AM–GM. Likewise \(q(z)\ge p^{2/n}\) for \(0\ne z\in P\). The full residue decoder already uses the first bound to estimate wrap counts. Here it controls rational orthogonal changes directly. [Named pole residues and their bounds](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md) · [Voight, Kneser’s method of neighbors, §3](https://jvoight.github.io/articles/kneser-033024.pdf)

## Exposing one fractional word by a reflection

Suppose \(x\in I\setminus R\), \(y\in R\setminus P\), and \(q(x)=q(y)=g\). At \(p>g^{n/2}\) the two exclusions hold automatically for nonzero words of that grade. The unique hyperplane reflection carrying \(x\) to \(y\) has primitive integral normal \(v=p(x-y)/d\), where \(d>0\) is the gcd of the coordinates of \(p(x-y)\). In particular \(p\nmid d\), and \(v\bmod pR\) is nonzero in \(\ell\). Set \(t=\langle px,y\rangle\). Then \(p\nmid t\) by polarity, and
\[
       d^2 q(v)=2p(pg-t).
\]
The least positive common denominator of the entries of \(s_v=1-2vv^{\mathsf t}/q(v)\) is \(q(v)/\gcd(2,q(v))\), since the products of the primitive coordinates of \(v\) have gcd one. Consequently
\[
       \operatorname{den}(s_v)=pM,\qquad
       p\nmid M,\qquad M\ge\tfrac12p^{\,1-2/n}.                 \tag{1}
\]
In particular \(M>1\) for the split primes and degrees above. Every lattice at the end of any chain of \(p\)-neighbors of \(R\) agrees with \(R\) at all other rational primes. Since \(I\) also agrees with \(R\) there, such an endpoint cannot be \(s_v I\). This concerns exposure of even one short integral word, and permits an arbitrary rational reflecting line. Formula (1) bounds the numerical extra denominator. Its binary length can still be polynomial in the supplied prime length.

## Reading one denominator residue

Assume \(p>(16n\,2^n)^{n/2}\), so the named-label polynomial-bit decoder applies at every integral grade \(g\le n\). For any such \(x,y\) write \(h=x\bar x\in R\). The congruence \(px\equiv py\bmod dR\) implies \(h\equiv y\bar y\bmod dR\), since \(p\) is a unit modulo \(d\). Every coefficient of each profile is a signed rotation pairing and has absolute value at most \(g\). Hence
\[
                 h\ne y\bar y\quad\Longrightarrow\quad d\le2g.     \tag{2}
\]
Given only \(M\bmod p\) for such a mismatched target, try \(1\le d\le2g\) and \(\epsilon\in\{1,2\}\), using \(q(v)=\epsilon pM\). This gives \(t\bmod p=-\epsilon M d^2/2\bmod p\). If \(w+P\) generates \(I/P\), the named scalar of \(x\) is \(t/\langle pw,y\rangle\bmod p\), with unit denominator by polarity. Run the decoder, check membership and grade, and, if checking the particular observation, recompute the primitive reflection denominator and its given residue. The true word occurs among at most \(4g\) candidates. A supplied residue at a false grade can only return genuine words of the checked grade. [Polynomial-bit named-label decoder](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md#one-supplied-scalar)

There is a fixed menu for each grade. For \(n\ge8\), \(2\le g\le n\), represent \(g-1\) as four integer squares and use them as the coefficients of \(z\) at sites \(1,2,3,4\), placing a nonzero one at site \(1\). Then \(z+\bar z\ne0\). The two targets \(y=1\pm z\) have grade \(g\) and distinct profiles, so at least one satisfies (2) for each \(x\). Including their negatives allows \(\langle x,y\rangle\le0\) without changing the profile. For that choice \(M=2(pg-t)/(\epsilon d^2)\ge p/(4g)\). Conversely a supplied full \(M\ge p/(4g)\) implies \(d\le4g\) from \(|t|\le pg\), even without knowing which profile mismatches. All four-square searches here have polynomial numerical cost in \(n\). One can try every menu and grade when a single residue is supplied without its target or grade. The grade-one case is the norm-one generator test on \(I\), since \(x\bar x\) is totally positive integral and has average one. Degree four also admits direct fixed-dimensional SVP. A menu of polynomially many targets does not supply their denominator residues. Acquiring one compatible residue for an actual first is the remaining task.

## Moving the whole cube

For any \(Q\in O_n(\mathbb Q)\) define \(U=\operatorname{im}(1-Q)\), \(S=R\cap U\), \(h=\dim U\), and \(\Delta=[R:R\cap Q R]\). There is a numerical upper bound on the covolume in its own Euclidean span,
\[
                 \operatorname{covol}(S)^2\le 2^h\Delta .          \tag{3}
\]
Indeed \(U^\perp=\ker(1-Q)\), and \(\operatorname{pr}_U R=S^\#\) by primitivity and self-duality. Put \(T=(1-Q)R=(1-Q)S^\#\); its covolume is \(|\det_U(1-Q)|/\operatorname{covol}(S)\). The image of \(T\) modulo \(R\) has size at most \(\Delta\), by equality of the two overlap indices of \(R\) and \(Q R\). Since \(T\cap R\subset S\), its covolume gives (3) using \(\|1-Q\|_{\rm op}\le2\).

Suppose \(Q R=I\). This supposition concerns the ordinary isometry class as well as the written neighbor. In fact it implies \(\mu(I)=1\), in which case a norm-one generator supplies a marked isometry. Now \(\Delta=p\), and \(R\cap U^\perp\subset P\) because \(Q\) fixes its elements. This complement has covolume \(\operatorname{covol}(S)\) by primitivity and unimodularity. For \(d_0=n-h>0\), the Hermite constant \(\gamma_{d_0}\) and the lower bound on nonzero vectors of \(P\) give
\[
      p^{\,2d_0/n}/\gamma_{d_0}^{\,d_0}
          \ \le\ \operatorname{covol}(S)^2\ \le\ 2^h p .           \tag{4}
\]
In particular \(p^{\,1-2h/n}\le2^h\gamma_{d_0}^{\,d_0}\). Using \(\gamma_j\le j\), a prime with \(\log p>n^2\log(2n)\) forces \(h\ge n/2\). A product of \(k\) real hyperplane reflections has \(\operatorname{rank}(1-Q)\le k\) by the rank inequality for a product. Thus even principal twists can require linearly many reflections to map the entire cube. Arbitrarily tall representatives of the principal unitary class are available from prescribed split-prime sampling. (4) concerns full-lattice transport. Equation (1) is the separate obstruction for a single first. [Class-prescribed split-prime representatives](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md)

More generally, if a rational orthogonal change with movement in a rational space \(U\) sends any fractional \(x\in I\) to an integral \(y\), then \(p(x-y)\bmod p\) spans the pole line and \(p(x-y)\in R\cap U\). Consequently \(R\cap U^\perp\subset P\) and the lower bound on \(\operatorname{covol}(S)^2\) in (4) holds for that \(U\), independently of \(\Delta\). For a supplied finite bank of movement spaces and supplied targets \(y\), the congruence inclusion is an elementary linear test modulo \(p\). For each remaining rank-\(h\) space, find a shortest nonzero word in \(I\cap(y+U)\) by integer normal form and ordinary rank-\(h\) CVP, using SVP when the affine slice contains zero. A bank covering a first in this way costs its cardinality times \(2^{O(h)}\operatorname{poly}(\text{written bits})\), including empty intersections. This prices a proposed family of spaces without enumerating rotations within a space.

There is also a way to acquire a covering bank from small movement rank and small cube overlap index. For an integral basis matrix of \(S\), let \(J\) index one nonsingular set of \(h\) rows. Every other nonzero row replaces some member of \(J\) in a nonsingular minor. Different added rows give distinct such minors. By Cauchy–Binet their squared sum, including the initial minor, is at most \(2^h\Delta\). Hence \(U\) lies in a coordinate subspace of dimension at most \(k=\min(n,h+2^h\Delta-1)\), taking \(k=0\) for the identity map. For *any* written rational lattice \(L\) in the cube coordinates, and every target \(y\) from a supplied bank, enumerate all coordinate spaces of dimension \(k\) and solve the corresponding affine shortest-nonzero tests as above. If a first of \(L\) is carried to a bank target by any unknown \(Q\) satisfying the two bounds, at least one inspected slice contains that first. The least returned word is then an original first. The algorithm costs \(\binom{n}{k}2^{O(k)}\operatorname{poly}(\text{written bits})\) per target, strict quasipolynomial at \(k=O(\log n)\). This also permits a root-of-unity or signed-permutation ambiguity when its target orbit can be enumerated within the budget. Large \(\Delta\) and the acquisition of a target bank remain separate from this criterion.

## Exact check at \(n=4,\ p=17\)

Take \(P=(2+\zeta_8)\) and \(I=sR\), with
\[
                s=(2+\zeta_8)/(2+\bar\zeta_8)
                  =(12+10\zeta_8-3\zeta_8^2+6\zeta_8^3)/17 .
\]
The eight signed rotations of \(s\) are all first words. For the 64 ordered pairs with signed coordinate unit targets, direct gcd evaluation gives

| Extra cofactor \(M\) | 3 | 5 | 7 | 11 | 23 | 29 |
|---|---:|---:|---:|---:|---:|---:|
| Number of reflections counted by ordered pair | 8 | 16 | 16 | 8 | 8 | 8 |

This attains the least integer allowed by (1). All ordinary isometries \(R\longrightarrow I\) are multiplication by \(s\) followed on the input side by one of the 384 signed permutations. Exact elimination gives 22 with displacement rank two, 192 with rank three, and 170 with rank four. The following replay uses only integer arithmetic apart from exact rational elimination.

```python
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import permutations, product
from math import gcd

def rank(matrix):
    a = [list(map(Fraction, row)) for row in matrix]
    r = 0
    for j in range(4):
        i = next((i for i in range(r, 4) if a[i][j]), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        for i in range(r + 1, 4):
            f = a[i][j] / a[r][j]
            a[i] = [z - f*w for z, w in zip(a[i], a[r])]
        r += 1
    return r

columns = [(12, 10, -3, 6)]
for j in range(3):
    c = columns[-1]
    columns.append((-c[-1], *c[:-1]))
extra = Counter()
for c in columns:
    for j, a, b in product(range(4), (-1, 1), (-1, 1)):
        v = [a*z - 17*b*(i == j) for i, z in enumerate(c)]
        norm = sum(z*z for z in v) // reduce(gcd, v)**2
        extra[norm // gcd(2, norm) // 17] += 1
assert extra == {3: 8, 5: 16, 7: 16, 11: 8, 23: 8, 29: 8}
counts = Counter()
for perm in permutations(range(4)):
    for signs in product((-1, 1), repeat=4):
        matrix = [[17*(i == j) - signs[j]*columns[perm[j]][i]
                   for j in range(4)] for i in range(4)]
        counts[rank(matrix)] += 1
assert counts == {2: 22, 3: 192, 4: 170}
```
