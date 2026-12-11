# Two-row congruences certify agreement at the first physical grade

Alexander Kolpakov

On the rank-three dyadic graph below, the images of pairs of evaluation rows determine every shortest word in polynomial bit time. The same rows, with the same physical energy, fail the usual soft Reed–Solomon agreement inequality under every separate allocation of energy to unary Hermitian row metrics. The failure persists if one also enforces the degree bound on repetitions of each field value. The graph has an inexpensive first grade. The separation concerns the information used to certify the decoder. [Physical Reed–Solomon readings](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md) · [Positive quadrature frames and the separate-budget test](AFFINE_QUADRATURE_FRAMES_FROM_A_HERMITIAN_GRAM.md)

## A test on the actual joint image

Let \(M\) be a written lattice with squared grade \(q\), and let \(\ell_i,\ell_j\) be evaluation rows in a number field \(E\). For a tested slope \(a\in E\), compute \(D_{ij,a}=(\ell_i-a\ell_j)M\) from the source basis by HNF. Given a positive coefficient norm \(q_E\), certify bounds \(b\le\min_{0\ne y\in D_{ij,a}}q_E(y)\) and \(q_E((\ell_i-a\ell_j)w)\le A q(w)\). The latter is a rational positive semidefinite matrix test. A zero image gives equality immediately. Otherwise \(AB<b\) proves \(\ell_i(w)=a\ell_j(w)\) throughout the original *closed* cap \(q(w)\le B\). A simple lower bound comes from containment in a known scaled coefficient lattice. An exact ideal minimum used in its place must be computed and charged. At \(AB=b\), the test alone gives no equality. One can explicitly inspect the whole tied shell or discard the edge. No choices of slope are free: using just \(a=1\) costs at most one difference calculation per tested pair. Every failed inequality costs the same matrix and image computations as a passing test.

For equality edges, intersect their linear equations with the original source. This gives a saturated physical section containing every word through \(B\). Its reduced optimization or cap list still needs a price. When the evaluations on a connected tree all coincide, two distinct sites suffice to compare values, and \(k\) distinct equal evaluations force a degree-\(<k\) polynomial to be constant. In this case the remaining physical section is unary, with metric obtained by restriction of \(q\). The test can succeed regardless of the size of the full two-reading table. The two-reading quotient metric prices individual image vectors. Here a quotient of the joint image certifies an equality on the whole physical ball. [Two-reading quotient metrics](TWO_READING_QUOTIENT_METRICS.md)

## A proper pair projection on a rank-three graph

Let \(n\ge4\) be a power of two, \(O=\mathbb Z[X]/(X^n+1)\), \(E=\mathbb Q O\), and \(q_0(v)=\sum_{j=0}^{n-1}v_j^2\) in the power basis. Set \(h=2\), \(N=2(n+1)h=4(n+1)\), and choose a power of two \(D\) with \(2N\le D<4N\). Take the sites

\[
 -1,\quad 0,\quad 1,\quad -1+j/D\quad(1\le j\le N-5),
 \quad 1/D,\quad 1+1/D .
\]

These are \(N\) distinct rational sites. The additional sites include one in each of \((-1,0),(0,1),(1,2)\). Put \(Q=128D^2\). Use the native homogeneous graph

\[
 M=\{(x,y,z)\in O^3:y\equiv z\equiv x\pmod {QO}\},\qquad
 q(x,y,z)=q_0(x)+q_0(y)+q_0(z).
\]

Its written basis over \(O\) is \((1,1,1),(0,Q,0),(0,0,Q)\). Let \(F\in E[T]_{\le2}\) take values \(x,y,z\) at \(-1,0,1\) respectively. Its evaluation vector in these three coordinates is

\[
 c(t)=\big(t(t-1)/2,\ 1-t^2,\ t(t+1)/2\big).
\]

The three prescribed anchors and one additional point in each gap form an interleaved six-point quadrature group. Include one group for each additional point. Adding sufficiently small positive multiples of their barycentric identities to the three anchor weights gives positive rational \(\beta_i\) with \(q(w)=\sum_i\beta_i q_0(F(t_i))\), for **this** physical polynomial and the stated sites. In particular \(\sum_i\beta_i=3\), by evaluation on a constant polynomial. This construction, including its rational weight sizes, is polynomial in \(N,n\) and the written bits. Every two rows have field rank two, and every three rows have field rank three. [Interleaving construction](AFFINE_QUADRATURE_FRAMES_FROM_A_HERMITIAN_GRAM.md)

Every row image is exactly \(O\). Indeed \(c(t)\) sums to one, its entries belong to \((2D^2)^{-1}\mathbb Z\), and the diagonal copy of \(O\) is present. For every two sites the same calculation gives

\[
 F(t_i)-F(t_j)\in (Q/(2D^2))O=64O.
\]

On \([-1,2]\) each entry of \(c(t)\) has absolute value at most three. Therefore \(q_0(F(t_i)-F(t_j))\le108 q(w)\). The known diagonal word \((1,1,1)\) supplies the original cap \(B=3\), so the difference has grade at most \(324<64^2\). Check just the \(N-1\) pairs incident with one named anchor. Every affordable polynomial is constant. The physical unary section has grade \(3q_0(u)\), and its complete cap list is zero and the \(2n\) signed coefficient axes. Thus the positive minimum is exactly three, and all ties are obtained by allocating one axis to all three original tracks. At the first empty integer grade, two, the same computation returns just zero. Each accepted or rejected cap candidate costs a direct source membership and grade check. The strict gap in the difference test needs no boundary oracle.

Alternatively put those \(2n+1\) actual symbols on every row. Every cap word hits every list, and \(N^2>hN(2n+1)\). Thus the physical Reed–Solomon decoder succeeds with the full ties. The lists take \(O(Nn)\) symbol records (at most \(O(Nn^2)\) ordinary coefficient entries). The basis, all star tests, all lists and the physical decoder have deterministic polynomial bit cost. Direct diagonal recovery avoids interpolation altogether. This is a proper field-rank-two projection of a field-rank-three source. A unary full-degree source viewed over a subfield has a different obstruction: the signed rotations of any nonzero ideal word already span the entire source over that subfield, so a proper homogeneous linear section cannot contain all its shortest words.

## Every separate budget fails at the same cap

Allow arbitrary positive unary Hermitian grades \(q_i\) (including their weights) satisfying \(\sum_iq_i(F_w(t_i))\le q(w)\). The relaxation admits independently chosen symbols \(v_i\in O\) whenever \(\sum_iq_i(v_i)\le3\). Let \(a_{i,v}\ge0\) be any finite collection of scores, extended by zero. Write \(W=\sum a_{i,v}^2>0\). We show that the minimum relaxed score \(S\) satisfies \(S^2<hW\), even if every value is allowed to occur at most \(h\) times in the independent tuples used below. This is the level-set constraint satisfied by each **nonconstant** polynomial of degree \(h\) or less. The true constant words are a separate permitted sector. Each budget is tested on its own. Simultaneously imposing several independently chosen budgets gives a different relaxation.

Every signed root \(\pm X^j\) has the same \(q_i\)-cost \(w_i\), since the metric is Hermitian and these roots act isometrically. Evaluating the physical bound on the diagonal root yields \(\sum_iw_i\le3\). For each pair of distinct basis axes \(e,f\), the parallelogram identity implies that one of \(q_i(e+f),q_i(e-f)\) is at most \(2w_i\). Include both global signs of that choice. Distinct axis pairs are disjoint, so row \(i\) has a set of \(K=2\binom n2=n(n-1)\) distinct two-taps of cost at most \(2w_i\), even for anisotropic metrics across embeddings.

Sort sites by \(w_i\), breaking ties by any fixed order. Choose \(h\) disjoint unordered pairs of sites uniformly. In each pair put zero on the heavier site and a uniform member of its cheaper partner's two-tap set on the cheaper site. Place exactly \(h\) copies of every signed root uniformly in the other \(N-2h=2nh\) positions. Each tuple costs at most \(\sum_iw_i\), since replacing the two roots in a pair costs at most twice the smaller weight. Each symbol occurs at most \(h\) times, counting zeros, roots and two-taps. All tuples are nonzero.

Set \(\eta=2h/N=1/(n+1)\) and \(u_i=(i-1)/(N-1)\) for the sorted indices. The marginal probability of zero is \(\eta u_i\), the total probability of the uniform two-tap set is \(\eta(1-u_i)\), and the total probability of the uniform roots is \(1-\eta\). These supports are disjoint. With \(P_i\) the site marginal and \(c_N=(2N-1)/(6(N-1))\), the identity \(\sum_i u_i^2=\sum_i(1-u_i)^2=Nc_N\) gives

\[
 \sum_i\|P_i\|_2^2
 =N\left[\frac{(1-\eta)^2}{2n}+\eta^2 c_N(1+1/K)\right]
 =h\left[\frac{n}{n+1}+\frac{2c_N(1+1/K)}{n+1}\right]<h .
\]

For \(n=4\) we have \(N=20,K=12\) and \(2c_N(1+1/K)=169/228<1\). Both factors decrease thereafter. The relaxation admits each tuple in the distribution, so \(S\le\sum_{i,v} P_i(v)a_{i,v}\le\sqrt{W\sum_i\|P_i\|_2^2}\). This proves the strict failure for arbitrary scores, lists, and every individual separate-budget calibration on the given rows. The pair certificate succeeds because a nonzero difference must spend at least \(64^2\) in the difference coordinate, a cost absent from those independently chosen symbols.

## Fixed modulus and growing normalized minimum

Two anchor pairs suffice, even when the modulus stays fixed and the radius grows relative to the determinant of the **whole** lattice. Keep the three original coordinate tracks, the interpolation anchors \(-1,0,1\), \(h=2\) and \(N=4(n+1)\). Set \(Q=8\). In addition to the anchors use \(-1/2,1/2\) and the \(N-5\) integers \(2,\ldots,N-4\). All sites are rational and distinct. For each extra integer, it and the two half-integers interleave the three anchors. The same fixed-anchor construction gives positive quadrature weights. At an integer site every entry of \(c(t)\) is integral. At a half-integer site every entry lies in \(\tfrac18\mathbb Z\). Since \(c(t)\) sums to one, \(F(t)=x+c_2(t)(y-x)+c_3(t)(z-x)\) in one-based coordinates. Every row therefore maps the actual graph onto \(O\).

Write \(a_1=1\) and, at each dyadic degree \(d\ge2\), set \(a_d(X)=(4+X)a_{d/2}(X^2)\). Equip each track with the invariant squared norm \(q_A(v)=q_0(a_n v)\), and the source with the sum on its three tracks. Equivalently, in the ordinary coefficient metric the physical lattice is \(a_n M\). The stated native congruences and reading rows are in the coordinate \(v\) before multiplication by \(a_n\). This family uses a nonconstant invariant Gram on the graph. Multiplication by \(a_n\) commutes with rational evaluations, so the original positive quadrature identity also holds for \(q_A\). The displayed recursion can be generated, and its Gram verified against the input, in polynomial bit time. [Binomial norm towers](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md)

For a word \(u(X^2)+Xv(X^2)\) put \(u'=a_{d/2}u\), \(v'=a_{d/2}v\). The two packets \(u'(X^2)\) and \(Xv'(X^2)\) are coefficient-orthogonal. Multiplication by \(4+X\) has least singular value at least three since \(X\) acts isometrically. If both packets are nonzero, the grade is at least \(18\mu_{d/2}\), where \(\mu_{d/2}\) is the scalar minimum at the previous degree. With just one packet occupied, its multiple by four and its shift by \(X\) are orthogonal and the grade is exactly 17 times its child grade. Consequently \(\mu_A=17^{\log_2 n}\); the complete first shell in the coordinate \(v\) consists precisely of the \(2n\) signed monomials. At the base the shortest integers are \(\pm1\). All comparisons are strict between the two cases.

The explicit diagonal root gives the cap \(B=3\mu_A\). The two proper pairs of anchor readings have differences \(y-x,z-y\in8O\), each of grade at most \(2B=6\mu_A<64\mu_A\). A nonzero difference would cost at least \(64\mu_A\), so both vanish. Every winning polynomial is constant, and all \(2n\) diagonal roots attain \(3\mu_A\). With cap \(3\mu_A-1\) the same test returns just zero. No bounds on the coefficients of nonanchor differences enter. The compact unary lists and the preceding proof against separate budgets apply verbatim with \(\sum w_i\le3\mu_A\); all scored symbols are still in the original row images. The source basis, Gram, rational sites, positive weights and all lists have polynomial written size and polynomial construction and verification cost. In particular the coefficient one-norm of \(a_n\) is at most \(5^{\log_2 n}\), and the nonanchor rational sites are at most \(N\).

For an ordinary rank-\(d\) lattice use the squared determinant scale \(g=\operatorname{covol}^{2/d}\) in its physical metric. Since \(|N(4+X)|=4^d+1\) in each dyadic degree \(d\ge2\), and a previous field element has its norm squared on extension, the scalar determinant scale is

\[
 g_A=16^{\log_2 n}\prod_{d=2,4,\ldots,n}(1+4^{-d})^{2/d}.
\]

The product is between one and two, since its logarithm is at most \(\sum_{d\ge2}4^{-d}=1/12\). The graph has index \(8^{2n}\) in \(O^3\), so its **whole** squared determinant scale is \(8^{4/3}g_A=16g_A\). The polynomial-time joint certificate therefore operates at

\[
 \frac{\mu(M)}{g(M)}=\frac{3\mu_A}{16g_A}
 \ge \frac{3}{32}\,n^{\log_2(17/16)}.
\]

The graph equations alone reduce this three-track family to its diagonal unary minimum. The priced recovery at this growing ratio uses the specified scalar Gram and its explicit first shell; an arbitrary unary Gram in the same graph would still require a unary minimum computation.
