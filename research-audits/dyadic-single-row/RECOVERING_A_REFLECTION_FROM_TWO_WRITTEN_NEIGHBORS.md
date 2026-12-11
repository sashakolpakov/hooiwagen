# Recovering a reflection from two written neighbors

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge4\), with its ordinary coefficient metric \(q(x)=\|x\|^2\), and write \(I=P/\bar P\) at the specified completely split odd degree-one prime \(P\mid p\). An exposing reflection sends a nonzero fractional \(x\in I\) to an integral \(y\in R\setminus P\). At grade \(g<p^{2/n}\) these conditions hold for any nonzero such pair. Given a second lattice \(T\) in the **same rational coordinates**, all hyperplane reflections taking \(I\) to \(T\) that can expose such a word occur on a deterministic polynomial-bit list. Neither the word nor its integral image is needed to form the list. Two charts exposing a common first give a polynomial-time original search when the two recovered normal lines are independent over the real subfield. A separate construction gives one chart that removes \(p\) at near-optimal numerical index, without a promise that its integral words include a first. [One-word denominator obstruction and four fixed targets](REFLECTION_DENOMINATORS_ON_A_SPLIT_PRIME_NEIGHBOR.md)

## A short primitive direction on a composite projective line

Given \(D\ge1\) and a subgroup \(C\subset(\mathbb Z/D)^n\) by generators, test by Smith form that \(C\) is cyclic of order \(D\). There is a deterministic bit-polynomial algorithm listing, up to sign, all primitive \(v\in\mathbb Z^n\) such that
\[
                    v\bmod D\in C,\qquad q(v)\le2D.                \tag{1}
\]
A primitive integral vector has order \(D\) modulo \(D\), so it generates the line. For \(D>2\) its exact nonzero coordinate support is the set of nonzero coordinate projections of \(C\), since \(\sqrt{2D}<D\).

Suppose first there are at least six nonzero coordinates. On a six-coordinate subset \(J\) of these, form the full-rank integral inverse image \(L_J\) of the projection of \(C\). If a desired vector exists, \(v_J\in L_J\) and all its entries are nonzero. For any \(w\in L_J\) with \(q(w)\le2D\), all minors \(v_iw_j-v_jw_i\) are multiples of \(D\). If \(w\) is independent of \(v_J\), the six rational ratios \(w_i/v_i\) form at least two groups, with at least five unordered pairs in different groups. The sum of squares of the minors is then at least \(5D^2\), contrary to the Cauchy–Binet bound \(q(v_J)q(w)\le4D^2\). One exact six-dimensional SVP therefore gives its projective restriction. Hold five coordinates fixed and apply this to each of the other support coordinates. Check the caps, nonzero coordinates and consistency on the overlap, reconstruct the primitive rational direction, and verify (1) on the full vector. There is at most one direction in this case. Failed data terminate in the same polynomial bit cost.

For support size \(1\) through \(5\), choose one nonzero anchor \(i\). On each pair \(i,j\) the inverse image of the projected cyclic group has covolume at least \(D\), since its residue group has size at most \(D\). If its shortest length is below \(\sqrt{D/2}\), every vector of length at most \(\sqrt{2D}\) is proportional to this shortest one by the planar determinant bound. Otherwise disjoint half-minimum disks give at most 25 points at that cap; two-dimensional reduction and ordinary disk enumeration list them. Try the resulting at most \(25^4\) rational ratio tuples, handling a single coordinate directly, and verify (1). Empty support gives no solution for \(D>2\). At \(D=1,2\) all possible normals have squared length at most four, so direct sparse enumeration suffices at any ambient rank. The pricing uses polynomially many integer normal forms and fixed-dimensional lattice calls in the input bit length, including \(\log D\). It uses no factorization of \(D\).

## Extracting the line

Write \(s_v=1-2vv^{\mathsf t}/q(v)\) for a primitive integral normal. If \(s_v x=y\) in the situation above, the earlier polar computation gives
\[
 \ell=pI\bmod pR=\langle v\bmod p\rangle,\quad
 D=\operatorname{den}(s_v)=pM,\quad p\nmid M,\quad
 q(v)=\epsilon pM,\quad \epsilon=\gcd(2,q(v)).
\]
At \(p\), \(s_v R\) is an integral unimodular \(p\)-neighbor of \(R\) with pole line \(\ell\), hence equals \(I\) locally. Indeed, for odd \(p\) two isotropic lifts modulo \(p^2\) of a fixed nonzero generator differ by \(p z\) with \(z\) in its perpendicular modulo \(p\). The line's perpendicular gives the same index-\(p\) intersection lattice in the two neighbors. Thus \(T_p=R_p\). At primes away from \(p\), \(T=s_v R\) locally. Consequently \(\operatorname{den}(T)=M\), the least positive integer making \(MT\) integral, and the overlap indices of \(T\) and \(R\) equal \(M\). In fact \(T\cap R=\{y\in R:\langle v,y\rangle=0\bmod M\}\). [Odd-prime neighbor construction](https://jvoight.github.io/articles/kneser-033024.pdf)

Compute \(M=\operatorname{den}(T)\) and reject \(p\mid M\). Compute \(C_0=MT\bmod MR\). This is precisely \(\langle v\bmod M\rangle\) on any genuine input. To see this locally at every prime factor of \(M\), use \(T=s_vR\) and \(M s_v z\equiv-[2/(\epsilon p)]\langle v,z\rangle v\bmod M\); the scalar is a local unit and \(\langle v,R\rangle=\mathbb Z\). This calculation includes powers of two, since even \(M\) forces \(\epsilon=2\). Smith form tests the claimed cyclic order. Use CRT to combine \(C_0\) and \(\ell\) into the order-\(D\) cyclic line modulo \(pM\). Apply (1), retain the two possible squared norms \(D,2D\), and check \(\operatorname{den}(s_v)=D\) and \(s_v I=T\) exactly on integral bases. The result contains all exposing reflections, and every returned map is a genuine isometry of the two written lattices. A returned map need not expose an affordable word. Because the pole line has no zero power-basis coordinates, there is at most one such reflecting hyperplane for \(n\ge8\). The same line reader recognizes \(s_vR=T\) for *any* rationally written \(T\), using \(D=\operatorname{den}(T)\) and \(C=DT\bmod DR\) directly.

## Using the recovered normals for original search

Assume \(p>(16n\,2^n)^{n/2}\) and a cap \(1\le B\le n\). The pole label then recovers its unique through-\(B\) word by LLL and nearest-plane rounding in \(P\). For a recovered \(v\), an exposed word and integral image satisfy \(px-py=dv\) for a nonzero *signed* integer \(d\). This holds because the difference is integral in the normal line and \(v\) is primitive. Thus \(px\bmod p=dv\bmod p\), and
\[
                       |d|\le 2\sqrt{pB/M}.
\]
Try each of these labels, checking both the cap and integrality of the reflected word. This lists **all** such exposed words in polynomial original-bit time whenever the displayed bound is polynomial in the input length. In particular it works at \(M\ge p/(4B)\). The four public target construction guarantees that a chart of at least this index exists for every first of grade \(2\le g\le n\); the construction of its written \(T\) still requires information about that first. [Exact named-coset decoder](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md)

For arbitrary \(M\) one can always try \(|d|\le2B\) first. For every remaining exposed word, \(x\bar x=y\bar y\) by the integral-profile congruence modulo \(|d|\) and the bound \(2B\) on every coefficient of the difference. Substituting \(y=x-dv/p\) now gives
\[
            \operatorname{Tr}_{K/F}(x/v)=d/p\in\mathbb Q,
            \qquad F=\mathbb Q(\zeta_{2n})^+,\quad K=\mathbb Q R .
\]
The inverse image of \(\mathbb Q\) here is a rational space of rank \(n/2+1\). Intersect it with \(I\) by HNF and solve SVP if a global first was promised among the exposed words. Every returned word is in the original lattice. If two written charts expose a common first with normals \(v_1,v_2\) and \(v_1/v_2\notin F\), either a bounded-\(d\) label from one chart recovers a first, or that first belongs to the simultaneous inverse image of \(\mathbb Q^2\) under the two trace maps. Those maps are independent over \(F\) by nondegeneracy of the quadratic field trace pairing, so the inverse image has rational dimension two. Try the verified normal pairs and return the cheapest of their actual words and the bounded-label outputs. Taking \(B=n\) needs no supplied first grade. All tests, including the real-field independence test, have deterministic polynomial original-bit cost. The common-first and coverage assumptions are necessary for these search guarantees.

## Removing the original prime without the second chart

LLL in the index-\(p^{n-1}\) lattice \(p/\bar P\) gives a vector of squared length at most \(2^{(n-1)/2}p^{2-2/n}<p^2\) under the same tall-prime hypothesis. It is nonzero modulo \(p\) and primitive reduction by its ordinary content leaves it in the pole line. The line is isotropic mod \(p\), so the resulting squared norm has \(p\)-valuation exactly one. Hence the local cancellation above applies even without a specified word. The computed image \(T=s_vI\) has index and denominator \(M\) prime to \(p\) with
\[
                  \tfrac12p^{1-2/n}\le M\le2^{(n-1)/2}p^{1-2/n}.
\]
Thus one rational reflection in polynomial bit time gives an isometric chart with the original prime removed. The explicit bounds allow \(M\) of large numerical size and the transported mark can differ from the power-basis mark. For a supplied chart, the hyperplane tests and trace sections above address exposure. This LLL construction alone supplies no assertion of exposure in its integral part.

## Typical classes and the cost of every exposing reflection

Count uniformly in the canonical unitary ideal classes \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). Fix \(t\ge0\). The fraction of classes for which **some split-prime presentation** admits an exposing reflection at any \(0<g\le n\) with \(M\le t p\) is at most
\[
        \min\!\left\{1,\ \exp(O(n))
                 \left(\frac{1+\sqrt t}{\sqrt n}\right)^{n/2}\right\}. \tag{2}
\]
Here exposure still requires a fractional source and \(y\in R\setminus P\), as is automatic for \(p>n^{n/2}\). The bound is uniform in \(t\), in the binary height of the prime, and in the choice of the integral target. In particular, there is an absolute \(\eta>0\) such that outside a fraction \(\exp(-\Omega(n))\), **every** such reflection has
\[
                       \eta n p < M\le 4np .
\]
For the upper bound use \(d^2\epsilon pM=2p(pg-\langle px,y\rangle)\le4p^2g\). Thus for these classes the exposure cost has the same order as its general numerical upper bound. For any of their tall-prime presentations satisfying \(2^{(n-1)/2}p^{-2/n}<\eta n\), the preceding LLL construction gives a written chart whose integral part contains no nonzero word through \(n\). Conversely, any supplied exposing chart on these classes gives at most a constant number of original pole labels in the signed-content test, since \(d^2\le4np/M\le4/\eta\). The LLL chart stays isometric to the source.

To prove (2), put \(m=n/2\), \(h=x\bar x\), \(h_y=y\bar y\). The signed content identity \(px-py=dv\) gives \(z=(h-h_y)/d\in O_F\) as above. For a real field element write \(A(z)=m^{-1}\sum_\sigma|\sigma z|\). The embedding inequality for the difference of the two squared absolute values, followed by Cauchy–Schwarz, gives
\[
                  A(z)\le 2\sqrt g\,\|x-y\|/|d|
                        =2\sqrt{\epsilon g M/p}.                     \tag{3}
\]
In particular if \(z\ne0\), norm AM–GM gives \(A(z)\ge1\) and \(M\ge p/(8g)\) even before averaging over classes.

The number of \(z\in O_F\) with \(A(z)\le b\) is at most \([2\mathrm e(1+b/\sqrt m)]^m\). In the real integral basis \(1,\zeta^i+\zeta^{-i}\), \(1\le i<m\), the real embedding matrix has orthogonal columns of squared lengths \(m,2m,\ldots,2m\). Its covolume is at least \(m^{m/2}\). By the same orthogonality the centered fundamental parallelotope has mean absolute embedding value at most \(\sqrt m\). Translate this cell by each counted integer, and compare with the cross-polytope of ordinary \(\ell_1\)-radius \(m(b+\sqrt m)\), of volume \(2^m[m(b+\sqrt m)]^m/m!\). This proves the stated count.

There are at most \((\mathrm e\sum_{j\in\mathbb Z}\exp(-j^2))^n\) integer targets \(y\) through grade \(n\). For each, \(z=0\) gives the single profile \(h_y\). Otherwise \(|d|\le2n\) by the coefficient bound on the difference of the profiles, and (3) permits at most \([2\mathrm e(1+4\sqrt t)]^m\) values of \(z\). Together \(y,z,d\) determine \(h\). Each such actual profile of grade at most \(n\) occurs in at most \(\exp(O(n))\) canonical classes: \(C=(x)I^{-1}\) is integral, \(C\bar C=(h)\) and \([C]=-[I]\). The dyadic prime gives no choice and each odd prime ideal has norm at least \(2n+1\), so the available positive exponents sum to \(O(n)\) by \(N(h)\le n^n\). This prices all cofactor allocations. Divide by \(\lvert\mathcal H\rvert=n^{n/4}\exp(O(n))\). Recharting a unitary ideal by a norm-one scalar preserves \(h\), so counting profiles once already includes every split-prime presentation of its class. [Integral profile counts and unitary class size](FLAT_PROFILE_GRADE_AND_SPREAD.md) · [Earlier class count for a bank of profile tubes](TENSOR_PROFILE_TUBES_IN_THE_ORIGINAL_METRIC.md)

## Finite checks

For \(n=8,\ p=257,\ s=(2+\zeta)/(2+\bar\zeta)\), take \(I=sR\), \(x=s\), \(y=-\zeta\). The primitive normal is
\[
                     v=(64,129,-1,2,-4,8,-16,32).
\]
Here \(d=3\), \(\operatorname{den}(s_v)=257\cdot43\), and the actual written \(T=s_vI\) has denominator 43. The following test recovers the normal from the two computed residue groups. For this finite replay a direct scalar loop replaces the six-dimensional lattice oracle; it is used only to check the finite cases. A second test exhausts all 1,024 six-site nonzero-coordinate lines modulo 5 and compares against all primitive vectors at the exact cap, including empty lines.

~~~python
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd, lcm

def primitive(v):
    c = reduce(gcd, v)
    if c == 0:
        return tuple(v)
    if next(z for z in v if z) < 0:
        c = -c
    return tuple(z // c for z in v)

def rotate(v):
    return [-v[-1], *v[:-1]]

p, M = 257, 43
a = [192, 130, -3, 6, -12, 24, -48, 96]
v = [64, 129, -1, 2, -4, 8, -16, 32]
D = p*M
assert sum(z*z for z in v) == 2*D
columns = []
for i in range(8):
    u = [Fraction(z, p) for z in a]
    k = sum(z*w for z, w in zip(u, v))/D
    columns.append([z-k*w for z, w in zip(u, v)])
    a = rotate(a)
assert lcm(*(z.denominator for col in columns for z in col)) == M
cols = [[int(M*z) % M for z in col] for col in columns]
off = next(col for col in cols if any(col))
assert all(all((u*off[2]-w*col[2]) % M == 0 for u,w in zip(col,off))
           for col in cols)
line = [(u + p*((w-u)*pow(p,-1,M) % M)) % D for u,w in zip(a,off)]

for j in range(5,8):
    sites = [0,1,2,3,4,j]
    vals = []
    for b in range(1,D):
        w = [(b*line[i]+D//2) % D-D//2 for i in sites]
        if any(w) and sum(z*z for z in w) <= 2*D:
            vals.append(primitive(w))
    assert set(vals) == {primitive([v[i] for i in sites])}

physical = {}
for w in product((-2,-1,1,2), repeat=6):
    if sum(z*z for z in w) <= 10:
        key = tuple(z*pow(w[0],-1,5) % 5 for z in w[1:])
        physical.setdefault(key,set()).add(primitive(w))
for tail in product(range(1,5), repeat=5):
    column = (1,*tail)
    dirs = set()
    for b in range(1,5):
        w = [((b*x+2) % 5)-2 for x in column]
        if sum(z*z for z in w) <= 10:
            dirs.add(primitive(w))
    assert dirs == physical.get(tail,set()) and len(dirs) <= 1
assert len(physical) == 224 and 4**5-len(physical) == 800
~~~
