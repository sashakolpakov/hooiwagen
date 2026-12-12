# Recovering short cyclotomic ideal vectors from their squares

Let \(n\ge2\) be a power of two, \(\zeta=\zeta_{2n}\), \(K=\mathbb Q(\zeta)\), and \(R=\mathbb Z[\zeta]\). The input is a rank-one module given by an integral scalar action and an invariant positive integral Gram matrix \(G\). Write \(c=\gcd_{ij}G_{ij}>0\) and \(q'(x)=x^{\mathsf T}Gx/c\). The content \(c\) is unchanged under an integral basis change.

**Bounded-search theorem.** On every free rank-one input, a deterministic classical algorithm lists exactly the nonzero words with \(q'(x)\le E\) in
\[
             2^{O(E^2\log^2(2n))}\operatorname{poly}(\beta)
\]
bit operations for integer \(E\ge1\), where \(\beta\) is the written input length including the threshold. The input need not give a free generator. The same algorithm works on additional fractional ideals under the computable tests below. Doubling \(E\) from one and minimizing on the first nonempty complete list gives exact SVP with this bound at \(E=\lambda_1(G)^2/c\), up to the absolute constant in the exponent. Fixed \(E\) gives \(2^{O(\log^2(2n))}\) time times a polynomial in the input. Polylogarithmic \(E\) gives quasipolynomial time.

## Listing algebraic integers with bounded mean absolute value

For \(u=\sum_{j=0}^{n-1}a_j\zeta^j\in R\) define \(A(u)=n^{-1}\sum_\tau|\tau u|\), using all \(n\) complex embeddings. Fourier inversion on the odd roots of \(X^n+1\) gives
\[
    a_j=\frac1n\sum_\tau \Re\bigl(\tau(u)\overline{\tau(\zeta)^j}\bigr),
    \qquad |a_j|\le A(u).
\]
Put \(M=2E\). Introduce the zero vector and the \(4n\) real vectors
\[
  d_{\tau,s}=\bigl(\Re(s\,\overline{\tau(\zeta)^j})\bigr)_{0\le j<n},
           \qquad s\in\{1,-1,i,-i\}.
\]
Splitting the real and imaginary parts at every embedding expresses the coefficient vector \(a\) as a nonnegative combination of these vectors. The sum of the coefficients is at most \(\sqrt2 A(u)\). If \(A(u)\le E\), the zero vector absorbs any unused weight, giving \(a\in M\operatorname{conv}\{d_{\tau,s},0\}\).

Approximate each atom coordinate by a rational in \([-1,1]\) within \(1/(16M)\). Rational intervals for the trigonometric values to \(O(\log(2M))\) fractional bits suffice. Starting from the empty integer prefix, try each next coordinate in \([-E,E]\cap\mathbb Z\). Retain a prefix if its distance in the maximum norm from the corresponding projection of \(M\) times the approximate convex hull is at most \(1/16\). This is rational linear feasibility. Every prefix of a true word passes.

The work bound must also count prefixes which have no integral completion. For any retained prefix of length \(j\), the feasibility weights are a probability distribution on the rational atoms. Take
\[
                   k=\lceil32 M^2\log(4n)\rceil
\]
independent samples. Coordinatewise Hoeffding bounds and a union bound over at most \(n\) coordinates show that the scaled empirical average is within \(1/4\) of its expectation in every prefix coordinate with positive probability. Each such average therefore rounds to that prefix, since \(1/4+1/16<1/2\). There are at most \((4n+1)^k\) ordered samples, so the same bound applies to the number of retained prefixes at each length. This counting argument leaves the search deterministic. It makes at most \(n(2E+1)(4n+1)^k\) calls to polynomial-time rational linear programming. The complete leaves form an explicitly generated superset of the desired algebraic integers. Checks on reconstructed words remove surplus leaves.

For an integral invariant module of any ring rank, the Hermitian value \(H'(v,v)=\sum_{j<n}\langle v,J^jv\rangle'\zeta^j\) belongs to \(R\). All its embeddings are positive for \(v\ne0\) and their mean is \(q'(v)\). Thus the same procedure lists a superset of every feasible Hermitian value at the same cost. One can filter this list by reality, total positivity, the trace bound and the computable Hermitian content ideal. Reconstructing \(v\) from one such value in arbitrary rank is a separate representation problem. [Earlier correlation search](CORRELATION_ROUTE.md) · [Hermitian content and its use in reconstruction](POLARIZATION_DECODING.md)

## Keeping the field square

For a rank-one input choose any nonzero rational module vector. Its scalar translates form a rational field basis and identify the input with a fractional ideal \(I\) by rational linear algebra. In this chart
\[
            q'(v)=\tfrac1n\operatorname{Tr}(\alpha' v\bar v),
                 \qquad P'=\alpha'I\bar I\subseteq R,
\]
where \(\alpha'\in K^+\) is totally positive and obtained from the rational Gram in the power basis. The normalized trace pairs that basis orthonormally with its conjugate. For \(v,w\in I\), the coefficients of \(\alpha'v\bar w\) are precisely the integral pairings of \(v\) with the scalar translates of \(w\). This proves the ideal inclusion.

Use \(t=1\) if \(\alpha'I^2\subseteq R\). Otherwise form the fractional ideal \(D=\bar I/I\). Since \(D\bar D=R\), the prescribed-generator algorithm determines in polynomial time whether \(D=tR\) for some \(t\bar t=1\), and supplies \(t\) on success. It applies to the written fractional ideal and uses no generator of \(I\). On every free input \(I=zR\), the element \(\bar z/z\) proves existence. For the returned \(t\), \(t\alpha'I^2=P'\). Both tests use polynomial-bit field and ideal arithmetic. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

Now every short word gives the algebraic integer
\[
                       u=t\alpha'v^2,\qquad A(u)=q'(v).
\]
The equality holds embedding by embedding before taking the mean, since \(|\tau(t)|=1\). For every nonzero candidate \(u\) on the Fourier list, find the roots in \(K\) of \(X^2-u/(t\alpha')\). There are at most two. Express each in the original basis, check integral membership and \(0<q'(v)\le E\), and remove duplicates. Every desired vector contributes its own candidate and every returned vector satisfies the original constraints. The field factorization is polynomial in the written degree and bit length. The same list can be filtered for a specified residue class. [Landau, polynomial factorization over number fields](https://doi.org/10.1137/0214015)

The exact replay uses \(I=(2+\zeta_8)R/3\), with a scrambled integral basis and a Gram for which \(\alpha'I^2\) has nonintegral coefficients. It recovers \(t\) through norm-one enumeration in \(D\), the small-dimensional counterpart of the prescribed-generator call. At \(n=4,E=2\), exact rational prefix tests retain \(5,25,125,585\) prefixes. Field root finding, membership and energy checks recover 32 nonzero words. Independent exhaustive search gives exactly the same set. [Exact Fourier, phase and field-root replay](../code/experiments/fourier_square_candidates.py)

## Trace coordinates at arbitrary conductor

Let \(K=\mathbb Q(\zeta_m)\), \(m\ge3\), \(n=\varphi(m)\) and \(R=O_K\). The same bounded-energy theorem holds at **every** conductor for free rank one. There is also a version for arbitrary fractional ideals in which the extra cost is an explicit finite index.

Starting with the input action and Gram, identify the lattice with a fractional ideal \(I\) using the orbit of any nonzero rational vector as a field basis. In this section use the **ordinary trace** to write \(q'(v)=q(v)/c=\operatorname{Tr}_{K/\mathbb Q}(\alpha v\bar v)\). Invariance under the root of unity makes the adjoint of each scalar its conjugate. Applying trace duality to the linear functional obtained by pairing with \(1\) then gives \(\alpha\), and positivity of the Gram makes \(\alpha\) totally positive. These operations are rational linear algebra. Integral pairings with all scalar translates give \(\alpha I\bar I\subseteq R^\vee\), where
\[
 R^\vee=\{y\in K:\operatorname{Tr}(yR)\subseteq\mathbb Z\}.
\]

Take \(t=1\), or compute \(t\) with \((t)I=\bar I\) and \(t\bar t=1\) by the prescribed-generator test on \(\bar I/I\). Its product with its conjugate is \(R\), as required by that test. On a free module \(I=(g)\), the element \(\bar g/g\) proves that the test succeeds even when the input omits \(g\). For any positive integer scale \(s\), put
\[
 U=(t\alpha/s)I^2,\qquad \Delta=[U:U\cap R^\vee].
\]
For a cap \(B\) on the original squared norm, set \(E=B/(cs)\). A deterministic algorithm lists the complete nonzero ball in
\[
  \Delta\,2^{O(\max(1,E)^2\log^2(2n))}\operatorname{poly}(\beta)
\]
bit operations, including the scale and cap in \(\beta\). In particular \(s=1\) and the successful phase test give \(\Delta=1\). Doubling the normalized energy cap from one gives exact SVP on every free rank-one input with the bound at \(E=\mu/c\). [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

To prove coverage, send \(y\in K\) to its \(n\) readings \(T_j(y)=\operatorname{Tr}(y\zeta_m^{-j})\), \(0\le j<n\). These powers are an integral basis, so \(T\) is invertible over \(\mathbb Q\) and \(T(R^\vee)=\mathbb Z^n\). Compute the \(\Delta\) offsets of \(T(U)\) modulo \(\mathbb Z^n\) by Smith form. For a desired vector use \(y=t\alpha v^2/s\). The sum of the absolute values of its conjugates is exactly \(q'(v)/s\le E\). Hence its readings are in a known translate of the integer grid and have absolute value at most \(E\).

Use the zero vector and the \(4n\) real atoms \((\Re(\eta\,\tau(\zeta_m^{-j})))_{j<n}\), with \(\eta\in\{1,-1,i,-i\}\) and \(\tau\) an embedding. Splitting each \(\tau(y)\) into real and imaginary parts writes \(T(y)\) as \(M=2\max(1,E)\) times a convex combination of these atoms. Approximate each atom coordinate by a rational in \([-1,1]\) with error at most \(1/(16M)\). For \(k=\lceil64M^2\log(4n)\rceil\), some ordered \(k\)-tuple from that distribution has scaled empirical average within \(1/4\) of the scaled approximate expectation in every coordinate, by Hoeffding's inequality and a union bound. Rational upper rounding of the sample count suffices. The total error is below \(1/2\). Enumerate all \((4n+1)^k\) tuples and round each scaled average to each shifted grid. Invert \(T\), factor \(X^2-sy/(t\alpha)\) in \(K[X]\), and check every root in the original ideal and Gram. This yields every desired vector and certifies an empty ball when all trials fail. The trace matrix, quotient representatives, rational atom approximations and field-root inputs have polynomial bit length. [Polynomial-time field factorization](https://doi.org/10.1137/0214015)

For example, at odd prime conductor \(p\) the ordinary trace form on \(R\) has primitive Gram \(p\,\mathrm{Id}-\mathbf1\mathbf1^\mathsf{T}\) and squared minimum \(p-1\), by AM–GM with equality at \(1\). At \(s=p\) all readings of \(u/p\), \(u\in R\), have the same fractional part since the trace of every power of \(\zeta_p\) is \(-1\bmod p\). All \(p\) fractional parts occur. Thus \(\Delta=p\) and \(E=(p-1)/p\) at the minimum. At \(p=5\) the replay exhausts the shifted grids in the enclosing coordinate box, factors the field quadratics and compares with independent enumeration. It finds an empty ball through three and all ten minima through four. [Exact shifted-grid replay](../code/experiments/cyclotomic_svp_bounds.py)

For a nonfree dyadic example, take the degree-32 ideal \(I=Q/\bar Q\) of this note, with \(N(Q)=193\) and \(Q\ne\bar Q\). In the ordinary-trace convention \(\alpha=1/32\), \(R^\vee=R/32\). At \(t=s=1\) the index is \([I^2:I^2\cap R]=193^2\), entirely from the denominator at \(\bar Q\). Thus the shifted grids also cover its norm-three vectors in the displayed bound. The index can grow rapidly on other ideals. [Ideal and minimum certificate](WITTPIC_ALLOCATION.md)

## Higher powers and an explicit ideal-class obstruction

For a chosen integer \(h\ge1\), test \(D^h\) for a generator \(t_h\) with \(t_h\bar t_h=1\). Principality of \(I^h\) suffices, by taking the quotient of a conjugate generator and that generator. On a successful test and for the candidate Hermitian value \(\sigma=\alpha'v\bar v\), use
\[
           u=t_h(\alpha'v^2)^h\in (P')^h,\qquad
           A(u)=M_h(\sigma):=\tfrac1n\operatorname{Tr}(\sigma^h).
\]
For true words the displayed average is an integer, since it extracts the constant coefficient of \(\sigma^h\in R\). Generate the positive candidate values \(\sigma\) by the Fourier list at budget \(E\). For each, the moment \(M_h(\sigma)\) is exactly computable. List possible \(u\) at that budget, take roots in \(K\) of \(X^{2h}-u/(t_h(\alpha')^h)\), and test \(\alpha'v\bar v=\sigma\), membership and original energy. Enumeration can be shared by all profiles with a common upper budget. With a bound \(T\) on the moments of every retained profile, the running time is
\[
     2^{O((E^2+T^2)\log^2(2n))}\operatorname{poly}(\beta,h).
\]
One may process just the profiles with \(M_h(\sigma)\le T\) to recover the solutions on those profiles. Certifying a negative answer for the original ball then requires coverage of every feasible profile. In particular \(M_1(\sigma)\le E\) is automatic, while \(E\) alone gives only \(M_h(\sigma)\le n^{h-1}E^h\). Scaling the original Gram by a positive integer leaves every normalized moment and cost unchanged.

For the degree-32 ideal \(I=\mathfrak p_{94}/\mathfrak p_{154}\) above 193, \(I\bar I=R\), the ordinary ideal class has order 17, and the canonical coefficient metric has squared minimum three. Take \(\alpha'=1\). If \(t\bar t=1\) and \(tI^a\bar I^b\subseteq R\), the ideal on the left has absolute norm one, so it equals \(R\). Its ideal class is \([I]^{a-b}\). Hence \(17\mid(a-b)\). This excludes every such phase-sensitive monomial with \(1\le|a-b|\le16\), including the first square. The seventeenth power of the square does admit a unitary multiplier. The same obstruction holds in every dyadic cyclotomic extension of this example. Indeed norm to the base preserves nonprincipality of this order-17 class across degrees coprime to 17. The extended canonical lattice is an orthogonal sum of copies of the base lattice, so its squared minimum remains three. [Order-17 certificate](WITTPIC_ALLOCATION.md) · [Extension and metric calculation](RAMIFIED_SHELL.md#an-unbounded-degree-genuinely-nonfree-family)

Two other input-dependent bounds avoid a unitary multiplier. For any explicitly found \(t\ne0\) with \(t\alpha'I^2\subset R\), the Fourier budget for the square can be taken to be the ceiling of \(n^{-1}\sum_\tau|\tau t|\,\tau\sigma\) on a given profile. A certified rational upper bound works as well. For any nonzero known \(a\) in the trace-dual ideal \((\alpha'\bar I)^{-1}\), the field element \(u=\alpha'v\bar a\) is integral and
\[
                   A(u)\le\sqrt{q'(v)q'(a)}
\]
by Cauchy–Schwarz on embeddings. Dividing candidates by \(\alpha'\bar a\) recovers words on any ideal for which this budget is affordable.

Even on the free module \(R\), primitive energy alone can grow arbitrarily. For \(n\ge4\) take \(\alpha'=M+\zeta+\bar\zeta\) with integer \(M>4\). The power-basis Gram has content one. A coordinate unit costs \(M\), and a word of coefficient squared norm at least two costs at least \(2(M-2)>M\). Its primitive squared minimum is exactly \(M\). On most nonfree ideal classes a linear-in-degree lower bound holds even after optimizing over all integral invariant metrics. [Metric-uniform ideal-class bound](IDEAL_CLASS_MINIMUM.md)

## Recovering a square near an unknown subfield element

Let \(F=\mathbb Q(\zeta^e)\subsetneq K\) be a lower dyadic cyclotomic field containing \(i\), and \(P=e^{-1}\operatorname{Tr}_{K/F}\). The map \(P\) extracts the coefficients at powers divisible by \(e\), preserves integrality and commutes with conjugation. As an average on each embedding fiber it is contractive in \(A\). Continue with a unitary \(t\) for which \(u=t\alpha'v^2\in R\) and set \(\sigma=\alpha'v\bar v\). Suppose
\[
            A(u-s)\le T \quad\hbox{for some unknown }s\in F\otimes_{\mathbb Q}\mathbb R .
\]
No upper bound on \(A(s)\) or \(\operatorname{Tr}(\sigma)\) is needed in this search. Put \(z=u-Pu,\ w=\sigma-P\sigma\). We have \(A(z)\le2T\). The positive embedding values of \(\sigma\) are the absolute values of the embeddings of \(u\). Hence \(A(\sigma-|s|)\le T\), where \(|s|\) is constant on each embedding fiber, and \(A(w)\le2T\). Both \(z,w\in R\). Generate possible residuals with the Fourier list at \(\lceil2T\rceil\), keep those with zero projection, and require \(w\) real. Trying the pairs costs \(2^{O((1+T)^2\log^2(2n))}\operatorname{poly}(\beta)\). Prefix digits at lower-field sites can be pinned to zero during the search. If the center \(s\) is actually supplied, testing prefixes translated by its known coefficients directly gives the same counting bound, even for a nonintegral center, with a slack for certified approximations if needed.

Write \(y=Pu\in F,\ a=P\sigma\in F^+\). Off the subfield, the equation \(u\bar u=\sigma^2\) becomes the \(F^+\)-linear system
\[
             y\bar z+\bar y z-2aw=(1-P)(w^2-z\bar z).
\]
Its unknowns are the two \(F^+\)-coordinates of \(y\) and the scalar \(a\). The remaining equation is \(y\bar y-a^2=P(w^2-z\bar z)\). At rank three there is at most one possible \((y,a)\). At rank two restrict this second equation to the affine solution line and solve a quadratic over \(F^+\). If this quadratic vanishes identically, the line contains no positive-profile solution. Indeed its nonzero direction \((h,b)\) then satisfies \(h\bar h=b^2\), so \(b\ne0\). A putative solution satisfies \(u\bar h+\bar u h=2\sigma b\) by comparing the linear coefficient on the line in the full field. Together with \(u\bar u=\sigma^2\), this forces \(u=(h/b)\sigma\) by equality in Cauchy–Schwarz. Therefore \(z=(h/b)w\), which makes the off-field system have rank at most one. At each surviving completion recover \(v\) by field square roots and verify it in the original input.

Consequently a minimum covered by this radius and having linear-system rank at least two suffices for an exact answer in the displayed time, even when its numerical energy is large. This is a coverage hypothesis. Processing only these completions yields verified candidates on an arbitrary input. On most canonical unimodular ideal classes every choice of phases and every proper CM subfield center requires \(T\ge c n\) for a minimum, for an absolute \(c>0\). [Counting the possible profiles and ideal classes](IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield)

If the profile \(\sigma\) is already available, the unknown \(a=P\sigma\) is fixed. For \(z\ne0\), the linear map \(y\mapsto y\bar z+\bar y z\) has rank at least one, as seen by evaluating it at \(1,i\). Along any remaining line the leading coefficient of \(y\bar y\) is nonzero. There are at most two completions. This fixed-profile variant also permits any nonzero \(t\) with \(t\alpha'I^2\subseteq R\), using \(u\bar u=t\bar t\,\sigma^2\) in the two equations and directly bounding the off-subfield part of \(u\).

The remaining ranks give precise reductions. If \(z=0\), then \(u\in F\). For a generator \(\gamma\) of the cyclic group \(\operatorname{Gal}(K/F)\), the ratio \(\gamma(v)/v\) is one of the roots of \(X^2-(t\alpha')/\gamma(t\alpha')\). For each root, the linear equation for \(v\) cuts out at most one \(F\)-line. Its intersection with \(I\) is explicit. Exact SVP there suffices when the line contains a parent minimum. Listing every word of a prescribed profile on that line requires solving the corresponding representation problem.

At rank one with \(z\ne0\), the two real components of \(z\) and \(w\) span a line over \(F^+\). Write \(z=c p,\ w=b p\) with \(c\in F,\ b\in F^+\), and real \(p\) of zero projection. If \(p\) has degree at most two over \(F^+\), then \(u\in F(p)\), a proper subfield whenever \([K:F]>2\). The same Galois-line reduction applies there. If the degree exceeds two, compare the three coefficients in \((y+cp)(\bar y+\bar c p)=(a+bp)^2\). They give \(c\bar c=b^2,\ y\bar y=a^2,\ y\bar c+\bar y c=2ab\). Here \(b\ne0\), and the equations force \(u=(c/b)\sigma\). Thus \(v/\bar v=c/(bt)\), and a linear equation restricts \(v\) to a line over \(K^+\). A uniform optimizer for these totally real children and a cheap radius guarantee on every input are still missing.

When \(F=\mathbb Q(i)\), \(P\sigma=q'(v)\) is an ordinary integer. If a numerical energy bound \(U\) is affordable, try every integer through \(U\), use each enumerated \(w\) to complete the profile, and apply fixed-profile recovery for \(z\ne0\). The \(z=0\) case reduces to a Gaussian line. In particular \(U=n\) suffices for a canonical unimodular minimum. The residual budget is an independent condition.

At degree four, the replay enumerates the off-field candidates and all bounded Gaussian centers. It recovers the same 32 words through energy two as exhaustive search. At degree eight, the rank-two equations and a single scalar quadratic recover all 16 minimizers of the square lattice from residuals enumerated through one. In two degree-16 examples and one degree-128 example, the replay receives the off-field parts of known minima and reconstructs both missing centers by the full-rank equations. Factoring the resulting squares gives both signs in each instance. Original Gram or prime-congruence checks confirm squared energies \(10,10,5\). These three cases verify the reconstruction step with supplied residuals. [Exact centered searches](../code/experiments/subfield_square_recovery.py)
