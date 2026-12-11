# Exact overlap descent by ordinary reflections

Alexander Kolpakov

Let \(R,T\) be commensurable integral unimodular lattices in one positive definite rational quadratic space of dimension \(n\), with \(q(x)=\langle x,x\rangle\). Write \(\Delta=[R:R\cap T]=[T:R\cap T]\), \(W=T+R\), and \(A=T\cap R=W^\#\). The following formula gives an input-only choice of ordinary isometries that reduces arbitrary binary-large overlap to an index with \(O(n^2)\) bits in deterministic polynomial time. The remaining numerical index need not be small. There are canonical marked unary examples of exponential index in which **every** nonincreasing sequence of reflections keeps the entire first shell outside the cube.

## One exact step

For a primitive \(z\in W\), choose \(t_0\in T,\ r_0\in R\) with \(z=t_0+r_0\), and put \(s_z=1-2\operatorname{pr}_{\mathbb Q z}\). Then
\[
 \frac{[R:R\cap s_zT]}{\Delta}
    = \frac{q(z)}{\gcd(2,q(r_0)-q(t_0))}.                            \tag{1}
\]
The ratio may be rational; the numerator index on the left is an integer. The formula includes all odd and dyadic primary parts simultaneously.

Indeed \(W'=s_zT+R\) and \(W\) have the same orthogonal projection on \(z^\perp\). The old pure line section is \(\mathbb Zz\). For \(s_z t+r\) to lie on this line one needs \(t+r=kz\) with \(k\in\mathbb Z\). All possibilities have \(t=kt_0+a,\ r=kr_0-a\), \(a\in A\). The coefficient of \(z\) in \(s_z t+r\) is exactly
\[
        [\,k(q(r_0)-q(t_0))-2\langle a,z\rangle\,]/q(z).
\]
Primitivity in \(W=A^\#\) gives \(\langle A,z\rangle=\mathbb Z\). This determines the entire new line section. The ratio of the two line covolumes is the ratio of the full covolumes since their projections coincide. Finally \(\operatorname{covol}(W)=1/\Delta\) and likewise for \(W'\), proving (1).

The function \(\chi(z)=q(r_0)-q(t_0)\bmod2\) is a computable additive character of \(W\). A change of decomposition changes the difference by twice an integral pairing with \(z\), and the cross terms for addition are even in each integral lattice. Thus the best ratio over all reflections is precisely
\[
                   \min\{\mu(W),\ \mu(\ker\chi)/2\}.                 \tag{2}
\]
Although the shortest even-parity vector could be twice a primitive odd vector, its ratio in the second expression then exceeds the primitive vector's ratio. More generally every nonprimitive multiple has quotient \(q(z)/\gcd(2,\chi(z))\) at least that of its primitive root, with the gcd understood using an integral lift of the character. This proves (2) without a primitive-SVP oracle. The two minima can be expensive. Equation (1) itself uses only rational lattice arithmetic once a vector has been chosen. For comparison, the one-place cleanup uses (1) on one split-prime neighbor, while the earlier reflective-neighbor search prices prescribed child symmetries. [Prime cleanup](RECOVERING_A_REFLECTION_FROM_TWO_WRITTEN_NEIGHBORS.md#removing-the-original-prime-without-the-second-chart) · [Earlier reflective-neighbor search](../../REFLECTIVE_NEIGHBOR_SVP.md)

## A bounded-height chart and a small-index exact finish

For \(n\ge2\), \(3/4\)-LLL in \(W\) supplies a primitive vector with \(q(z)\le2^{(n-1)/2}\Delta^{-2/n}\). Therefore one step gives
\[
                    \Delta'\le2^{(n-1)/2}\Delta^{1-2/n}.             \tag{3}
\]
Let \(b=n(n-1)/4\), and stop once \(\Delta\le 2^{\lceil b\rceil+1}\), an integer threshold. Above it each step strictly improves the index. For \(n>2\), \(\log_2\Delta'-b\le(1-2/n)(\log_2\Delta-b)\); \(n=2\) needs at most one step. Thus \(O(n\log(2+\log(2\Delta_0)))\) iterations suffice for initial index \(\Delta_0\). The output is an exact rational isometry of the original \(T\) into the final chart. Carry its original mark by conjugation if needed.

For clarity, take the fixed \(R\) as \(\mathbb Z^n\) with the identity metric for the following bit bounds and the dynamic program. At step \(i\), \(\Delta_i T_i\subset R\) and \(\Delta_i R\subset T_i\). Reset the current lattice by the column Hermite form of \(\Delta_i T_i\), of index \(\Delta_i^n\) in \(R\); all entries need \(O(n\log(2\Delta_i))\) bits. Similar normal forms give \(W_i\), the line and any decomposition. In a step actually taken the bound in (3) gives \(q(z)<1\). The integral normal \(\Delta_i z\) thus has squared length at most \(\Delta_i^2\), bounding a common denominator of the reflection by \(\Delta_i^2\). The product of these denominators bounds the accumulated isometry denominator, and its orthogonal matrix entries have absolute value at most one. Hence the total transport, inverse, conjugated mark, intermediate HNFs and final first-word pullback have polynomially many bits in \(n\) and the original input length. Use rational Gram-LLL for the analogous descent (3) relative to a general unimodular \(R\).

A block oracle gives an optional stronger index bound. Slide reduction with \(2\le k\le n/2\) gives a length factor \(k^{O(n/k)}\) relative to the shortest vector using a polynomial number of exact block SVP calls of rank \(k\). Combined with \(\gamma_n\le n\), this replaces the squared constant in (3) by \(n k^{O(n/k)}\). The same recurrence stops at \(\log_2\Delta=O(n\log n+(n^2/k)\log k)\). Use exact ordinary \(2^{O(k)}\) SVP and \(k\) of order \(\log^2 n\) for strict quasipolynomial cost at original bit height; small dimensions can be solved directly. This is a bit bound on the index. [Aggarwal, Li, Nguyen and Stephens-Davidowitz, slide reduction, Theorem 1](https://arxiv.org/abs/1908.03724)

At *any* trial with measured overlap \(\Delta\), one can solve the original shortest-word problem in \(\operatorname{poly}(n,\Delta,\text{written bits})\) for the cubic reference. Compute \(A=R\cap T_i\) and the two finite groups \(R/A,T_i/A\), each of order \(\Delta\). For each of the \(\Delta\) representatives \(t\in T_i\) of the second group, minimize over \(t+A\) through \(B=n\); Minkowski's cube bound gives this incumbent on any unimodular input. Before optimization subtract the coordinatewise nearest integer vector \(u\) to \(t\). In \(R/A\) a dynamic program over coordinates chooses integers \(k_j\) with total syndrome \(u\bmod A\) and costs \(((t-u)_j+k_j)^2\). Include every \(k_j\) of absolute value at most \(1+\sqrt{B}\), and record whether a nonzero final coordinate has occurred. A minimum and its predecessors suffice per group state and this extra bit. Then \(t-u+k\) ranges over the desired coset, and replay plus the saved inverse gives a genuine original first even when no first is integral in the final chart. This handles noncyclic groups. The corresponding prime chart algorithm already uses a one-syndrome table. [Coefficient dynamic programming on a known-index chart](GROWING_MINIMA_ON_SINGLE_UNITARY_PRIME_TWISTS.md)

The same test can succeed at exponential *total* index. For the full-rank column HNF of an integral multiple of \(T_i\) in the cube coordinates, join row index \(j\) to index \(k\) whenever column \(k\), with pivot \(k\), has a nonzero entry in row \(j\). Each connected component gives an actual coordinate summand of \(T_i\). This is the finest such partition: for an existing product, interleaving the component HNFs in original pivot order already satisfies all global column-HNF conditions. By uniqueness no entry can join different factors. Each summand is unimodular, by self-duality of the orthogonal product. Compute its overlap with the corresponding coordinate cube, apply the same dynamic program in that component, and take the smallest result. This prices the sum of the block costs without any supplied decomposition. Conversely, for every cubic chart, the \(\binom ns\) distinct zero-one coordinate words of weight \(s\) have distinct residues modulo \(R\cap T_i\) whenever \(2s<\mu(T_i)\): a collision gives a nonzero shorter word in \(T_i\). Hence a linear-minimum source requires exponential total overlap in *every* ordinary chart relative to the cube, independently of the method of choosing the isometry.

## A canonical class where every nonincreasing path misses the first

In degree 32 take \(P=(577,\zeta_{64}-557)\) and \(T=P/\bar P\). In cubic power coordinates the nonzero residues of \(W=\bar P^{-1}\) modulo \(R\), multiplied by \(577\), are \(t(1,557,\ldots,557^{31})\bmod577\) for \(t\ne0\). Centering independently in each coordinate minimizes the physical cost over \(R\). Exhaustion of the 576 scalars gives minimum squared numerator \(743753>2\cdot577^2\). Thus any noninteger primitive vector \(z\in W\) increases the overlap under its reflection, by a factor at least \(743753/(2\cdot577^2)>1\). For every primitive integral \(z\), use \(t_0=0,\ r_0=z\) in (1). A nonincreasing step then has \(q(z)=1\) or \(2\) and its reflection is a signed coordinate permutation preserving \(R\). After any such permutation the identical criterion applies in the moved coordinates.

The first grade of \(T\) is three and its whole first shell is fractional. Its integral section \(P\) contains no grade-one or grade-two word by the order-64 evaluation, and no grade-three word since \(H=\langle557\rangle\) satisfies \(H\cap(1-H)=\varnothing\) in \(\mathbb F_{577}\). Every fractional member has grade greater than two by the preceding bound on \(W\). To obtain grade three, start with the centered coordinates for \(t=1\) and flip their nearest lifts at sites \(2,9,13,15\), numbered from zero. The resulting numerator \(v\) has \(q(v)=3\cdot577^2\). At each prime over 577 except \(\bar P\), the initial residue already vanishes by the root-of-unity sum. At \(P\) the check \(v(46717)=0\bmod577^2\), at the Hensel lift of 557, gives the additional factor required for \(v/577\in T\).

Extend this ideal to every dyadic degree \(n=32e\) with its native metric and usual mark. The extension and cube each split into \(e\) orthogonal copies in relative power coordinates. The overlap is \(577^e\). A noninteger vector in the sum lattice still costs more than two; all original firsts at three are single fractional lower packets. Consequently no sequence of ordinary reflections with nonincreasing indices can expose a first as a cubic integral word. Even allowing all index ties only applies signed permutations. This is an obstruction for that descent rule on the given coordinates, including exponentially large terminal indices. The HNF component test instead recovers blocks of rank at most 32 and overlap at most 577 directly from the pair, and recovers an original first in polynomial time. It makes no assertion that every presentation of that class reaches the same terminal chart.

~~~python
p, n, a = 577, 32, 557
assert pow(a, n, p) == p-1
roots = [pow(a, j, p) for j in range(n)]
H = set(roots) | {(-h) % p for h in roots}
assert len(H) == 64 and not (H & {(1-h) % p for h in H})

def centered(t):
    return [(t*h + p//2) % p - p//2 for h in roots]

assert min(sum(z*z for z in centered(t)) for t in range(1,p)) == 743753
assert 743753 > 2*p*p
v = centered(1)
for j in (2,9,13,15):
    v[j] += -p if v[j] > 0 else p
assert sum(z*z for z in v) == 3*p*p
r = 46717
assert r % p == a and pow(r,n,p*p) == p*p-1
assert sum(z*pow(r,j,p*p) for j,z in enumerate(v)) % (p*p) == 0
~~~
