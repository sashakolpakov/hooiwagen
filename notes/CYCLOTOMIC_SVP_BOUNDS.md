# Exact SVP over cyclotomic fields at bounded index

Let \(K=\mathbb Q(\zeta_m)\), \(R=\mathbb Z[\zeta_m]\), \(n=\varphi(m)\), and \(D=rn\). Suppose a basis gives coordinates for a full lattice \(L\subseteq R^r\). Its index is \(H=[R^r:L]\). Use the canonical squared norm
\[
 q_0(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}\sum_{j=1}^r x_j\bar x_j .
\]
The objective is to minimize the given positive rational form \(q\) on \(L\setminus\{0\}\). Let \(0<a\le b\) satisfy \(a q_0\le q\le b q_0\), and put \(\kappa=b/a\). Thus the canonical metric, at any scale, admits \(\kappa=1\). The bit length of the input is \(\beta\).

**Theorem.** Suppose \(H\le 2^{C\log^2(2D)}\) and \(\kappa\le K_0\), for fixed \(C,K_0\). A deterministic algorithm returns an exact shortest vector and all ties in
\[
     2^{O_{C,K_0}(\log^2(2D))}\operatorname{poly}(\beta)
\]
bit operations **for every conductor**. For \(H\le (2D)^C\) the algorithm is polynomial time. More generally, a supplied cap \(B\) on \(q\) can be searched in \((2D)^{O_A(1+B/a)}\operatorname{poly}(\beta)\) whenever \(B/a\le\log^A(2D)\) for fixed \(A>0\), with arbitrary index.

This includes nonfree modules. A \(\mathbb Z\)-basis in the given field coordinates suffices. From it one computes \(H\) by integer linear algebra and checks both metric inequalities by rational positive-semidefiniteness tests. One can find \(a,b\) within a factor two of the respective extremal generalized eigenvalues by testing powers of two. The bit lengths of the rational Grams bound the number of tests polynomially.

**Rank-one corollary.** Given only a rational Gram and its isometric cyclotomic action, one can recognize whether the lattice is a scaled canonical integral ideal of index at most \(X\), and recover the coordinates, in \(O(X^3)\operatorname{poly}(\beta+\log(2X))\) bit operations. The scale can be unknown. Thus the same exact-SVP bounds hold on this class at every conductor, including nonprincipal ideals.

## 1. Bound the radius before searching

The \(D\) vectors \(\zeta_m^j e_i\), \(0\le j<n\), form an integral basis of \(R^r\) and have \(q_0=1\). On each support of \(k\) basis elements choose signs so their sum \(u\) satisfies \(q_0(u)\le k\). Independent signs give expected squared norm \(k\). Equivalently, one can choose the cheaper sign at each addition. Distinct supports give distinct points.

Choose the least \(k\le D/2\) with \(\binom Dk>H\). Two points have the same residue modulo \(L\). Their difference is nonzero and has \(q_0\le4k\) by the triangle inequality. Consequently
\[
    \mu_q(L)\le 4bk,\qquad
    q_0(v)\le E:=4\kappa k\quad\text{for every minimizer }v.
\]
The algorithm needs only the binomial comparison. If no such \(k\) exists, \(H e_1\in L\) gives the fallback \(E=\kappa H^2\). Since \(\binom Dk\ge(D/k)^k\), the quasipolynomial index bound gives \(k=O_C(\log(2D))\) in sufficiently large dimension. Polynomial index gives \(k=O_C(1)\). In the finitely many remaining dimensions the fallback is bounded in terms of \(C,K_0\).

## 2. Bound the number of roots of unity in a short vector

For \(x\in R\), write \(h(x)=\operatorname{Tr}(x\bar x)/n\). Let \(\ell_m(x)\) be the least number of signed \(m\)-th roots of unity summing to \(x\), with \(\ell_m(0)=0\).

**Conductor-independent bound.** For every fixed \(\epsilon>0\) there is a constant \(C_\epsilon\) such that \(\ell_m(x)\le C_\epsilon h(x)^{1+\epsilon}\) for all nonzero \(x\). Loxton's proof bounds the **mean square** below by \(c\,t\exp(-d\log t/\log\log t)\) for sufficiently large \(t\), where \(t\) is the least number of arbitrary roots of unity and \(d>\log 2\) is fixed. This dominates \(t^{1/(1+\epsilon)}\) up to a constant. Also \(h(x)\ge1\) by the nonzero integral norm. [Loxton, §6, equation (6.1) and its consequence on p. 82](https://matwbn.icm.edu.pl/ksiazki/aa/aa22/aa2216.pdf#page=13)

The letters can be taken in the input field without increasing their number. Start with a common multiple \(M\) of \(m\) and the letter orders. Remove one extra prime factor \(p\) at a time, writing the sum in powers of a primitive \(p\)-power root over \(\mathbb Q(\zeta_{M/p})\). When \(p^2\mid M\), the relative basis forces every nonconstant group to sum to zero, so keep only the constant group. When \(p\parallel M\) and \(p\nmid m\), the minimal polynomial \(1+T+\cdots+T^{p-1}\) forces the nonconstant coefficient sums to be equal. The original value is the constant coefficient minus any one of these sums. Both operations retain at most the original number of signed letters. Iterating ends at \(m\).

For a tuple with \(q_0(x)\le E\), the shortest expressions in its individual coordinates use at most \(T=\lceil C_\epsilon\max(1,E)^{1+\epsilon}\rceil\) letters in total, since \(\sum_i h(x_i)^{1+\epsilon}\le E^{1+\epsilon}\).

## 3. Enumerate the first root of each component and the ratios on a tree

In a shortest expression in each coordinate, every nonempty subsum is nonzero, since a zero subsum could be deleted. Join two occurrences in the same coordinate when the order \(s\) of their ratio satisfies \(\varphi(s)\le T^2\). Write \(x_C\) for the sum in a connected component \(C\). Each \(q_0(x_C)\ge1\) by AM–GM on its nonzero integral field norm.

Different coordinates are orthogonal. In one coordinate the inner product of two roots with ratio of order \(s\) is \(\mu(s)/\varphi(s)\), the average of the primitive \(s\)-th roots, where \(\mu\) is the Möbius function. This identity follows from Möbius inversion on the sum of all \(s\)-th roots. Across components its absolute value is at most \(1/T^2\). There are at most \(T(T-1)\) ordered pairs of distinct occurrences. Consequently
\[
  \#\{C\}\le\sum_C q_0(x_C)
       \le q_0(x)+T(T-1)/T^2 < E+1 .
\]
In particular at most \(\lceil E\rceil\) letters need an unrestricted choice of coordinate and root.

To enumerate, start each component with any signed coordinate root and traverse a spanning tree. Each subsequent letter can be specified by a previous letter and a ratio of order \(s\) with \(\varphi(s)\le T^2\). The elementary bound \(s\le2\varphi(s)^2\) gives \(s\le2T^4\). Summing \(\varphi(s)\) through \(2T^4\) bounds the number of available ratios by \(O(T^8)\), independently of \(m\). One can produce the ratios by scanning the powers of a generator of the signed roots, a cyclic group of order \(\operatorname{lcm}(2,m)\). Likewise \(m\le2n^2\), so a component's first letter costs only \(O(\log(2D))\) bits.

Enumerate sequences of up to \(T\) letters with at most \(\lceil E\rceil\) unrestricted choices. At each other position try every earlier position as parent and every available ratio in its coordinate. This includes a traversal of every required expression. The logarithm of the total number of trials, **including failed ones**, is
\[
 O\big((1+E)\log(2D)+T\log(2T)\big).
\]
Indeed the positions of unrestricted choices cost at most \(T\) bits, and the other letters each take \(O(\log(2T))\) bits. Sum in \(K^r\), test membership in the input basis, evaluate the original form, and keep the least nonzero energy and all ties. For a threshold search retain exactly the nonzero points with \(q\le B\). The partial sums can be updated by one root at a time, and field arithmetic and the tests have polynomial bit cost in the input and the logarithm of the length bound. Repeated points can be removed by sorting.

For \(E=O(\log(2D))\), take \(\epsilon=1/2\). Then \(T\log(2T)=O(\log^2(2D))\). For constant \(E\), this term is constant. For \(E\le\log^A(2D)\), take \(\epsilon=1/(2A)\), so \(T\log(2T)=O_A((1+E)\log(2D))\). This proves the theorem, taking \(E=B/a\) for a supplied cap. The constants are independent of the field.

### An explicit length bound for the finite searches

At every conductor one also has
\[
  \ell_m(x)\le A_m h(x),\qquad A_m=\prod_{p\mid m}\frac{2(p-1)}p .
\]
At conductor one this follows from \(|z|\le z^2\) on \(\mathbb Z\). For \(p^e\parallel m\), put \(F=\mathbb Q(\zeta_{m/p})\) and take \(\xi\) of order \(p^e\). Write \(x=\sum_{j=0}^{p-1}a_j\xi^j\) with \(a_j\in O_F\). If \(e\ge2\), relative trace kills the cross terms, so \(h(x)=\sum_jh(a_j)\). If \(e=1\), averaging over the primitive \(p\)-th roots gives
\[
  \sum_{i,j=0}^{p-1} h(a_i-a_j)=2(p-1)h(x).
\]
Some \(i\) has \(\sum_jh(a_j-a_i)\le 2(p-1)h(x)/p\). Replacing all coefficients by \(a_j-a_i\) leaves \(x\) unchanged since \(\sum_j\xi^j=0\). Induction gives the claimed product, with a factor of one at \(p=2\). If \(m\) has \(w\) distinct odd prime divisors, \(A_m\le2^w\). At fixed \(w\), direct enumeration of up to \(\lfloor A_m E\rfloor\) terms already proves the stated running time. [Cassels's trace identities as recorded by Loxton, §2](https://matwbn.icm.edu.pl/ksiazki/aa/aa22/aa2216.pdf#page=2)

## 4. Recover hidden rank-one coordinates at an unknown scale

Write the rank-one input in field coordinates using the orbit of any nonzero rational vector. This identifies it with a fractional ideal \(I\). Invariance gives \(\langle ax,y\rangle=\langle x,\bar a y\rangle\) for every \(a\in K\). Trace duality therefore recovers the totally positive \(\alpha\in K^+\) with \(q(x)=\operatorname{Tr}(\alpha x\bar x)\) by solving a rational linear system. We seek an integral ideal \(A\), a scalar \(u\in K^\times\), and a squared scale \(d>0\) such that \(uI=A\) and \(q(x)=d q_0(ux)\). Every \(R\)-linear isomorphism of two fractional ideals extends to multiplication by such a \(u\).

Let \(\delta=\det(q_0|R)\) in the integral power basis, computed from its trace Gram. For each integer \(1\le H\le X\) the only possible scale is
\[
 d=\left(\frac{\det G}{\delta H^2}\right)^{1/n}.
\]
It must be rational, as seen by evaluating the two forms on any nonzero input vector. Test this by exact integer roots on numerator and denominator. Set \(w=n\alpha/d\), so the isometry condition is \(u\bar u=w\). The integral ideal we seek must satisfy \(A\bar A=J:=w I\bar I\). Discard a trial unless \(J\subset R\) and \([R:J]=H^2\).

Enumerate the \(H^2\) residue classes \(z\) in \(R/J\) by Hermite normal form. Try \(A=J+Rz\), keeping the ideals of index \(H\) with \(A\bar A=J\). Every solution satisfies \(J\subseteq A\). The quotient \(R/J\) is a product of quotients by prime powers, each a principal ideal ring, so a tuple of local generators generates \(A/J\). Thus every solution appears. The enumeration uses Hermite forms without factoring \(J\).

For each retained \(A\), put \(V=A I^{-1}\). Then \(V\bar V=wR\). The Lenstra–Silverberg prescribed-generator algorithm decides in deterministic polynomial time whether \(V=uR\) with \(u\bar u=w\) and supplies \(u\) on success. Multiplication by \(u\) gives the promised coordinates with \(\kappa=1\). Pull every minimum back by \(u^{-1}\). Exhausting the candidates certifies that no scaled canonical chart of index at most \(X\) exists. There are \(\sum_{H\le X}H^2=O(X^3)\) trials, each with polynomial bit cost by exact lattice and ideal arithmetic. For the unscaled dyadic case the discriminant group gives a shorter recognition proof. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2) · [Dyadic recognition](SMALL_INDEX_IDEAL_SVP.md)

## What remains for worst-case SVP

The small-index, bounded-distortion coordinates cannot cover every dyadic rank-one input. The repo gives integral unimodular lattices with \(\mu_q(L)\ge c_1 n\) in growing degree. In any dyadic coordinates \(L\subset R\) of index \(H\), the coefficient Gram on \(R\) is the identity, so the determinant of \(q_0\) on \(L\) is \(H^2\). Taking determinants in \(q\ge a q_0\) gives \(a\le H^{-2/n}\). Step 1 then forces
\[
    \kappa\ \ge\ \frac{c_1 n H^{2/n}}{4k}.
\]
For \(H\le2^{C\log^2(2n)}\) this is \(\Omega_C(n/\log(2n))\). A uniform proof needs an algorithm that also handles this regime. For marked dyadic rank one, the certified quantum list returns all shortest vectors in zero-error expected quasipolynomial time whenever \(\mu_q(L)\le c(\det G)^{1/n}\) for any fixed rational \(c>0\). On these unimodular examples the determinant scale is one. [Ideal-class lower bound](IDEAL_CLASS_MINIMUM.md) · [Certified complete list](advent-2026-working/FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19h-complete-affine-balls-in-every-fixed-native-rank) · [Higher-rank value-ideal bounds](PROJECTOR_NORM_RECOVERY.md)

For the repo's split-prime ideal the native coordinates have \(\kappa=1\) and \(H=p\), with \(2^{n/4}\le p<2^{1+n/4}\). Let \(\omega\) be the residue of \(\zeta_{2n}\) at that prime. Splitting a vector as \(u(\zeta_{2n}^2)+\zeta_{2n}v(\zeta_{2n}^2)\) imposes the exact condition
\[
        u(\omega^2)+\omega v(\omega^2)=0\pmod p .
\]
Independent child minima need not satisfy this equation. Every orthogonal pair of complementary half-field coordinates has a congruence quotient of order at least \(p\) on this family. An unrestricted recursion needs a bound on finding a compatible pair that attains the parent minimum, including the cost of the search. [Compatibility index at the split](ORTHOGONAL_CONDUCTOR_INDEX.md)

Allowing every conductor introduces a separate complexity consequence. Liu, Feng and Pan give a deterministic polynomial-time reduction from Exact Cover by 3-Sets to exact Euclidean SVP on free rank-two modules at **odd prime conductors**, in the canonical metric. The field degree and the written input size are polynomial in the source instance. Comparing an exact search output's squared norm with the threshold decides that instance. Thus an unrestricted classical quasipolynomial bound would put NP in quasipolynomial time, and a bounded-error quantum bound would put NP in bounded-error quantum quasipolynomial time. The implication leaves the dyadic Euclidean question open. [Liu, Feng and Pan, Theorem 1.1 and Corollary 1.2](https://arxiv.org/html/2609.01469v2#S1.SS1)

## Exact checks

The replay uses the explicit \(A_m\) bound. It compares the complete returned balls with independent integer Gram enumeration and also searches below each minimum. Energies here are **unnormalized** integral traces.

| \(m\) | Ring rank | Input | Index | Squared minimum | Minimizers |
| ---: | ---: | --- | ---: | ---: | ---: |
| 8 | 1 | Evaluation at \(2\bmod17\) equal to zero | 17 | 20 | 8 |
| 9 | 2 | Sum of the two evaluations at \(4\bmod19\) equal to zero, coordinate weights \(1,2\) | 19 | 18 | 36 |
| 15 | 1 | The ideal \((1-\zeta_{15}^3)R\) | 25 | 20 | 60 |

A separate test runs the component enumeration in \(\mathbb Q(\zeta_{35})\). Two unrestricted roots, three letters in total, and 22 allowed ratios among the 70 roots recover all 1,610 nonzero points of mean squared norm at most two. Independent integer enumeration verifies the complete ball at this cutoff. The point \(1+\zeta_7+\zeta_7^2\) has mean squared norm two and first appears at three letters.

For the hidden-coordinate test, the input is a scrambled Gram and action at \(m=15\). The recognition algorithm excludes every index through 24, finds index 25 and squared scale \(d=56\), and recovers all 60 minimizers of squared length 140 in the written basis. The finite test substitutes exhaustive small-dimensional enumeration for the prescribed-generator call and verifies the full shell by an independent rational Gram search. [Hidden-ideal replay](../code/experiments/hidden_cyclotomic_ideal.gp)

Run the complete-ball comparisons with `python3 experiments/cyclotomic_svp_bounds.py` and the hidden-ideal check with `gp -q -f experiments/hidden_cyclotomic_ideal.gp`. For free rank one there is also a bound from an abstract Gram matrix and scalar action using the trace dual. [Exact enumeration replay](../code/experiments/cyclotomic_svp_bounds.py) · [Rank-one reconstruction at arbitrary conductor](FOURIER_SQUARE_RECOVERY.md#trace-coordinates-at-arbitrary-conductor)
