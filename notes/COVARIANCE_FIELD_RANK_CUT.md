# Recovering a lower-field cut from native covariance

Let \(F=\mathbb Q(Z)\) have dyadic conductor and degree \(m\), and write \(S=\mathbb Z[Z]\). Use coefficient squared length \(q\) in the power basis. Write a physical word as \(x\in S^k\) and suppose a priced source has a nonempty native part of nonzero physical words with \(q(x)\le B\). Its native law \(\mu\) can be weighted and can have repeated outputs. For preserving a shortest word use a source on the first occupied energy grade. Under another invariant metric \(B\) can be any valid coefficient bound. The final search uses the original metric and lattice.

Suppose some unknown \(F\)-space \(U\subset F^k\) of rank at most \(r<k\) carries at least \(1-\delta\) of \(\mu\). An example is a source of words whose residue vectors lie, except for mass \(\delta\), in an unknown rank-\(r\) space modulo \(\mathfrak q\). If \(N\mathfrak q>B^{m(r+1)/2}\), the coordinate projection argument implies that these inliers lie in an exact \(F\)-space of rank at most \(r\). The construction below needs neither the residue space nor an exact reading of any native word. It uses only root counts and degree-two physical moments. [Lifting residue spaces](COORDINATE_PROFILE_LIFT.md)

## Finding a short field relation

For any chosen set \(J\) of \(r+1\) slots, define
\[
    Q_J(a)=\mathbb E_\mu\,q\left(\sum_{j\in J} a_j x_j\right),\qquad a\in S^J .
\]
This quadratic form is invariant under simultaneous multiplication of \(a\) by \(Z\). Its entries are written linear combinations of degree-two root moments. For each physical word, negacyclic convolution and Cauchy–Schwarz give
\[
       q\left(\sum_{j\in J}a_j x_j\right)\le mB\,q(a).
\]
In fact the norm of multiplication by \(a_j\) on physical coefficients is at most \(\|a_j\|_1\le\sqrt{m q(a_j)}\). Sum the norm bounds and apply Cauchy–Schwarz over \(j\).

There is a nonzero integral relation \(a_*\) on the projected inliers with
\[
             q(a_*)\le C=(r+1)(r!)^2(mB)^r .
\]
Choose independent rows among the actual projected inliers. If their rank is \(d\le r\), restrict them to \(d\) pivot columns and one extra column. The signed cofactors of this \(d\)-by-\((d+1)\) matrix, extended by zero, give a relation with a nonzero pivot minor. The \(d=0\) case uses a coordinate vector. For \(d\ge1\), the squared coefficient length of each \(d\)-fold product in a minor is at most \(m^{d-1}B^d\). Summing its \(d!\) terms and then the squared cofactor lengths gives the bound. This proves existence without using these rows as algorithm input. The outliers therefore give
\[
                           Q_J(a_*)\le \delta\,mB C .
\]

## Root moment accuracy and the invariant metric

The following accuracy condition suffices. A nonnegative root filter gives weight one on the native paths relative to the source weights and has total foreign weight at most \(\tau\) times total native weight. Normalize its root mass and contract its degree-two moments. If \(\widetilde Q_J\) is its form, pointwise positivity and the convolution bound give
\[
        (1+\tau)^{-1} Q_J\ \preceq\ \widetilde Q_J\
                         \preceq\ Q_J+\tau mB\,I .
\]
Here \(I\) is the coefficient Euclidean metric. The bound uses the coefficient cap on both native and foreign paths contributing to the contractions. A written positive cyclic filter with failure level \(\epsilon\), applied to the fitted nonnegative path weight, gives \(\tau\le\epsilon E/N\), where \(E\) is the fitted foreign weight and \(N\) is the corresponding native weight. An explicit upper bound for \(\tau\) can be certified from root contractions alone. Indeed, if \(U_0=N+E\) and \(D_\epsilon\) is the filtered root weight, then
\[
 E\le (U_0-D_\epsilon)/(1-\epsilon),\qquad N=U_0-E.
\]
Use outward rounding and a positive lower bound on \(N\). Geometrically tighten \(\epsilon\) until the lower bound is comparable to \(N\). The number and cost of contractions are polynomial in \(1+E/N\), \(1/\tau\), the modulus bit length and the written transfer cost. Root moment evaluations need never be conditioned on a physical prefix. The same inequalities apply with arbitrary fixed nonnegative path weights if the weighted contractions are priced. [Positive character filter](SINGLE_MARK_NATIVE_RECOVERY.md#histograms-using-additive-phases)

Fix a rational upper bound \(A\ge1\) on the **length** approximation factor of Theorem B(b) at ordinary dimension \(m(r+1)\), using the constant in the stated approximation theorem. Set
\[
                \lambda=(64k A^2 C)^{-1},\qquad
                \delta+\tau\le \lambda/(mB).
\]
Compute a rational form \(\widehat Q_J\) to additive operator error at most \(\lambda/4\) for \(\widetilde Q_J\). Normalize the moment intervals using the same certified positive root normalizer. Coefficients of \(\widetilde Q_J\) have magnitude at most \(mB\), so one can charge entrywise precision at most \(\lambda/(4m(r+1))\) after interval propagation. Averaging the rational form over simultaneous coefficient rotations by \(Z\) makes it exactly invariant. This averaging cannot increase the error because the true filtered form is invariant in \(a\). Use
\[
                           G_J=\widehat Q_J+\lambda I .
\]
It is rational, strictly positive and \(Z\)-invariant since \(G_J\succeq\widetilde Q_J+3\lambda I/4\). Clearing one positive common denominator gives an integral invariant lattice metric on \(S^{r+1}\); the length approximation factor is unaffected.

Apply the public Theorem B(b) on this rank-\((r+1)\) module and take its first nonzero vector \(a\). The output guarantee is for lengths, so
\[
 \begin{aligned}
 G_J(a)&\le A^2\min_{z\ne0} G_J(z)\le A^2G_J(a_*),\\
 G_J(a_*)&\le C\big(mB(\delta+\tau)+5\lambda/4\big)\le9C\lambda/4,\\
 Q_J(a)&\le (1+\tau)G_J(a)<1/(2k).
 \end{aligned}
\]
The last inequality uses \(\tau\le1\). Since every nonzero integral field element has coefficient squared length at least one, the exact equation \(\sum a_jx_j=0\) misses less than \(1/(2k)\) of the true native law. This can be certified without supplying \(\delta\): evaluate the measured upper bound \((1+\tau)G_J(a)\) exactly and accept only if it is below the threshold. The denominator bit length and output coefficient lengths are charged. In a successful call \(q(a)\le 4G_J(a)/(3\lambda)\). The published approximation routine has expected quasipolynomial quantum time for polylogarithmic module rank, polynomial in the written input length. The exponent \(A^2\) above accounts for the squared objective. [Published theorem and formal boundary](PUBLISHED_BOUNDARY.md)

## Keeping a common native word across the cuts

Start with the full ambient \(F^k\) or the already certified search subspace. Whenever its rank exceeds \(r\), select \(r+1\) original physical coordinate functionals independent on that current space. Ordinary \(F\)-linear algebra finds them. A nonzero \(a\) on those slots gives a new strict rank cut. Reuse the **same unconditioned** degree-two moments to find every row. The inlier relation bound applies to every selected projection, including a projection chosen after previous calls. Each accepted equation loses less than \(1/(2k)\) in the original native law. Fewer than or equal to \(k\) cuts reach \(F\)-rank at most \(r\), and their intersection retains at least half the original native law by a union bound. Intersect it with the original lattice by integer kernel computation.

For \(r=\operatorname{polylog}(mk)\), quasipolynomial numerical \(B\) and relative leakage, all needed inverse accuracies are quasipolynomial. There are at most \(k\) approximate module calls and no proliferation of conditioned branches. The remaining search inside the rank-\(r\) output is a separate cost. At polylogarithmic ordinary dimension \(mr\) it can be priced by exact lattice enumeration. At large \(m\) the result is a preserving field-rank cut. This does not provide an unconditional near-containment theorem. An ungated source uniform on a whole invariant native shell cannot satisfy the hypothesis for \(r\ll k\): the \(k\) cyclic translates of a nonzero word by \(1,X,\ldots,X^{k-1}\) are \(F\)-independent, so any \(F\)-rank-\(r\) space captures at most fraction \(r/k\) of such a source. A gated or weighted source can avoid that obstruction. Access to full physical-prefix Grams and affordable relative leakage already permits direct sampling, while this cut needs only the root moments.

## A weighted native replay over the quartic field

Take \(n=16\), \(p=1601\), \(\omega=109\), and \(Z=X^4\), with four slots of degree four. The prime and energy gate were chosen during exploratory work on small native inputs. The supplied weight depends only on physical slot energies. It is \(2^{40}\) when those energies are \((1,1,1,2)\), and one otherwise. The source uses no word or field subspace. Two half catalogues of 3,729 records each compute the root count and covariance by joining opposite residues and complementary energies. For the diagonal Gram blocks each half contributes its moments times the other's count. The cross blocks use products of first moments. This computes the root matrix without visiting or retaining a complete native word.

Grades one through four are empty. The grade-five occupation is 128, with eight paths receiving the large weight and 120 weight-one outliers. The receiver uses the joined weighted degree-two moments only. Exact integral Gram LLL serves as the finite metric oracle, and each purported relation passes the same \(1/(2k)\) test by rational arithmetic. Three relations of squared coefficient lengths two, two and three cut the field rank from four to one. Exact original-lattice enumeration on that line visits 25 nodes and recovers all eight heavily weighted shortest words. A separate enumeration of 174,881 physical words verifies the minimum and the eight surviving words. Their four physical slots are all occupied. The finite test uses exact native moments, so its fitted foreign leakage is zero. [Replay](../code/experiments/covariance_field_rank_cut.py)

An input shell can have heavy field profiles even when its physical words are individually light. When further joint scalar histograms are affordable, CRT list recovery can also handle a candidate field line below majority. [Hermitian and CRT profile readout](HERMITIAN_SCALAR_PROFILE_READOUT.md)
