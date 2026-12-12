# Field-valued cuts from the native syndrome

A single field-valued row computed from the original prime gives a complete set of lower-field equations covering the original coefficient ball. One certificate bounds how many rotated readings may be nonzero. A second computes a list of affordable right-hand sides in one lower-field ideal. The latter works on a degree-16 example where every minimum gives two nonzero readings and the first certificate cannot succeed for any choice of row. [Exact replay](../code/experiments/native_syndrome_spectral_cut.py)

## The local row and its physical readings

Let \(n=dm\) be a power of two, \(d\ge2\), \(K=\mathbb Q(X)\) for a primitive \(2n\)-th root \(X\), \(Y=X^d\) and \(F=\mathbb Q(Y)\). Use the integral power bases of \(R=\mathbb Z[X]\) and \(S=\mathbb Z[Y]\). Let \(\omega\bmod p\) have order \(2n\) at an odd prime, \(P=(p,X-\omega)\) and \(\mathfrak q=(p,Y-\omega^d)\). Write a physical word as \(f=\sum_{l<d}X^lz_l\). Its squared coefficient length is \(q(f)=\sum_l q(z_l)\).

Take a nonzero integral row \(U=(U_0,\ldots,U_{d-1})\), and let \(I=\sum_l SU_l\). Put \(h=v_{\mathfrak q}(I)\). The required input check is
\[
 (p^{-h}U_l\bmod\mathfrak q)_{l<d}=\lambda(1,\omega,\ldots,\omega^{d-1}),\qquad
 \lambda\in\mathbb F_p^\times .
\]
Reduction takes place in \(S_{\mathfrak q}\), where \(p\) is a uniformizer. Away from \(\mathfrak q\), \(I\) can have arbitrary content. An input construction forms the integer kernel of evaluation at the other \(d-1\) upper primes above \(\mathfrak q\), runs LLL, and tests the resulting rows as coefficients of \(G=\sum_{l<d}X^{-l}U_l\). In the primitive case \(h=0\) the geometric sum and an invertible \(d\)-point Fourier matrix identify the accepted rows exactly by checking \(G(\omega)\ne0\bmod p\). Each donor may be checked independently.

For \(0\le k<d\), let \(c_k\) be the constant \(X\)-slot of \(X^kGf\). Equivalently it is \(U\) applied to the \(d\) slots of \(X^kf\). Every \(f\in P\) has \(c_k\in\mathfrak q I\), including when \(h>0\). Conversely, an integral \(f\) satisfying even one of these inclusions is native because \(\lambda\omega^k\ne0\bmod p\). The map \(f\mapsto(c_0,\dots,c_{d-1})\) is an invertible \(F\)-linear map. Multiplication by \(G\ne0\) is invertible over \(K\), and extraction of the \(d\) constant slots just permutes the \(d\) coefficients, multiplying \(d-1\) of them by \(Y\).

## A short-support certificate

For each complex embedding \(\sigma:F\to\mathbb C\) set \(M_\sigma=\max_{\rho^d=\sigma Y}|G(\rho)|\). Every \(M_\sigma\) is positive. Fourier orthogonality gives
\[
 \sum_k|\sigma c_k|^2
 =\frac1d\sum_{\rho^d=\sigma Y}|G(\rho)f(\rho)|^2
 \le M_\sigma^2 \sum_l|\sigma z_l|^2 .
\]
For \(q(f)\le B\), Hölder's inequality over the \(m\) embeddings, followed by arithmetic-geometric mean, gives
\[
 \sum_k |N_{F/\mathbb Q} c_k|^{2/m}
 \le\prod_\sigma\left(\sum_k|\sigma c_k|^2\right)^{1/m}
 \le B\left(\prod_\sigma M_\sigma^2\right)^{1/m}.
\]
Indeed \(m^{-1}\sum_{\sigma,l}|\sigma z_l|^2=q(f)\). Each nonzero \(c_k\in\mathfrak q I\) has absolute norm at least \(p\,NI\), with \(NI=[S:I]\). Thus the number of nonzero readings is at most
\[
 s=\min\left(d,\ \left\lfloor
 B\,\frac{(\prod_\sigma M_\sigma^2)^{1/m}}{(p\,NI)^{2/m}}
 \right\rfloor\right).
\]
One can use any certified upper enclosure in this floor. If \(s<d\), the \(d\) homogeneous sections \(c_k=0\) cover the ball. Alternatively enumerate the \(\binom ds\) candidate supports and set every other reading to zero. Each resulting physical subspace has \(F\)-dimension \(s\), so HNF supplies its original integral lattice. For fixed residual dimension over a growing \(F\), the price of the remaining original-metric lattice problem still matters.

There is an intrinsic limitation on this certificate. At a prime over \(\mathfrak q\) with upper root \(\rho\ne\omega\), the reduction of \(p^{-h}G\) is \(\lambda\sum_{l<d}(\omega/\rho)^l=0\). At \(\rho=\omega\) it is \(d\lambda\ne0\). Hence
\[
 (G)\ \subseteq\ I R\!\!\prod_{\substack{\mathfrak P\mid\mathfrak q\\\mathfrak P\ne P}}\!\!\mathfrak P,
 \qquad
 |N_{K/\mathbb Q}G|\ge (NI)^d p^{d-1}.
\]
The product of maxima dominates the geometric mean in each fiber, so the expression inside the floor is at least \(B/p^{2/n}\). To certify \(s<d\) it is necessary that \(B<d\,p^{2/n}\). At linear dense energies and bounded \(p^{1/n}\) this excludes all \(d=\operatorname{polylog}n\) for this norm test.

## An affordable lower-field output

Use the same \(G\) to give the lower ideal \(\mathfrak q I\) the squared norm
\[
 Q_G(c)=\frac1m\sum_\sigma\frac{|\sigma c|^2}{M_\sigma^2}.
\]
The Fourier bound gives \(\sum_k Q_G(c_k)\le q(f)\). Consequently the following procedure covers the whole native ball.

1. List the elements \(c\in\mathfrak q I\) with \(Q_G(c)\le B/d\).
2. For every listed \(c\) and \(0\le k<d\), solve the integral equation \(c_k=c\) and retain its points of original energy at most \(B\).

There are at most \(d\) sections per listed lower-field element. Each nonempty section is an affine translate of a rank-\((d-1)\) module over \(S\) in original physical coordinates. The Fourier estimate proves that at least one section contains each affordable word. In particular, a certified lower-field minimum greater than \(B/d\) supplies the zero-only cover even when the norm certificate fails. A large lower-field list or a costly residual CVP still needs to be charged. This is a conditional reduction in general dimension.

One can use rational invariant metrics instead by taking conjugate weights \(\sigma\gamma\le 1/M_\sigma^2\) for known totally positive \(\gamma\in F\). Direct interval enumeration also suffices. Every candidate has \(q(c)\le (B/d)\max_\sigma M_\sigma^2\), so Euclidean enumeration followed by rigorous embedding bounds gives a complete list. A precision cap may safely keep all ambiguous boundary points as extra labels. This costs the actual number of outer candidates for that implementation.

## Binomial inputs of growing energy

Suppose \(a\ge4\) is even, \(p=a^n+1\) is prime and \(\omega=a\). Take \(U_l=a^l\), hence \(I=S\), for any \(d\mid n\), \(d\ge2\). Since \(|\rho|=1\),
\[
 M_\sigma=\frac{|a^d-\sigma Y|}{\min_{\rho^d=\sigma Y}|a-\rho|}.
\]
The denominator is at least \(a-1\) and \(N_F(a^d-Y)=p\). The support bound at \(B=a^2+1\) is therefore at most \(\lfloor(a^2+1)/(a-1)^2\rfloor=1\). Here \(P=(a-X)R\) by equality of indices. Its shortest words are exactly the signed monomial multiples of \(a-X\), since \(q((a-X)u)=(a-1)^2q(u)+a\,q((1-X)u)\), and the last squared length is positive and even for \(u\ne0\). For \(f=a-X\) the only nonzero reading is \(c_{d-1}=a^d-Y\). These examples attain the support bound. With \(n=32,a=30,d=4\) the certified upper ratio is \(901/841\), and the replay checks all 64 signed rotations. The family is conditional on primality of each indicated integer. [Growing-base native computation](GROWING_BASE_AFFINE_FOLDS.md)

## A nonbinomial input with necessary affine sections

At \(n=16,p=577,\omega=33\), ordinary native LLL supplies a physical upper bound of four. The replay derives the complementary donors from the supplied prime and root, before solving any original section. It uses 160-bit Arb enclosures for both the spectral bounds and output screening, and exact rational Gram–Schmidt enumeration for every original affine section. A separate enumeration of the full original lattice checks all reported words after completion. The donor positions and the two choices of cap are finite test choices.

| Slots \(d\) | Complementary LLL row (one-based) | Cap | Norm bound before flooring | Outer candidates | Lower output labels | Original sections | Occupied sections | Original enumeration nodes across sections |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 4 | 5.034250 | 25 | 1 | 4 | 4 | 1,432 |
| 2 | 4 | 5 | 6.351959 | 2,273 | 369 | 738 | 322 | 7,996 |

At cap four the lower ideal admits only zero at the permitted cost. The four homogeneous sections recover zero and all 96 shortest words. At cap five the universal norm threshold already fails, since \(5>2\cdot577^{1/8}\). Every one of the 96 shortest words has **both** readings nonzero for the selected donor. The affine sections recover zero, all 96 words of energy four and all 256 words of energy five. Duplicate physical lifts are counted once. This establishes a finite use of the nonzero labels beyond the intrinsic zero-certificate threshold. A bound for acquiring comparably small lists on arbitrary dense native inputs remains open.

## A crowded lower output class can produce an original word

For the native ideal, the image ideal \(J=\operatorname{slot}_0(GP)\) equals \(\mathfrak q I\). Indeed the projection of \(GR\) is \(I\) by signed rotations of the slots. Away from \(\mathfrak q\), \(P\) becomes the whole ring after localizing the lower ring. At \(\mathfrak q\) the syndrome gives \(J\subseteq\mathfrak q I\), while \(pR\subset P\) implies \(pI\subseteq J\). These have the same local valuation \(h+1\). The other rotated projections have the same image. Thus \(GP\subseteq JR\), and its integral index there is
\[
 \Delta=[JR:GP]=\frac{|N_KG|\,p}{(p\,NI)^d}.
\]
A label \(c\in J\) determines a class \([c]\in JR/GP\) by placing it in the constant slot. Only \(D=[J:(GP)\cap F]\le\Delta\) classes occur, and their keys are computable by HNF. For equal keys \(G^{-1}(c-c')\) lies in \(P\). The metric on such axis differences is the lower squared norm with weights
\[
 \alpha_\sigma=\frac1d\sum_{\rho^d=\sigma Y}|G(\rho)|^{-2}.
\]
Write \(w_\sigma=M_\sigma^{-2}\). Suppose \(2\alpha_\sigma\le d\,w_\sigma\) for every \(\sigma\). Every light label \(Q_G(c)\le B/d\) then has \(Q_\alpha(c)\le B/2\). Any \(m+2\) distinct labels in one key yield a nonzero native difference through \(B\). Otherwise each pair in that bucket would have strictly negative real inner product under \(Q_\alpha\). Such a set in \(m\)-dimensional real space has at most \(m+1\) elements. To see this, an affine dependence of \(m+2\) points equates two convex combinations on disjoint supports; the squared norm of their shared value would be strictly negative.

Consequently once \((m+1)D+1\) light labels are available, some pair gives a checked physical word at the tested cap. If this never happens, there are at most \((m+1)D\) labels to use in the affine sections. The same pair rule works whenever the \(m+2\) tested points lie in any one \(Q_\alpha\)-ball of squared radius \(B/2\), even when the uniform distortion inequality fails. A larger actual set can be processed incrementally; obtaining the labels has its own cost.

For example, at \(n=16,p=577,\omega=33\) use \(d=8\), the first complementary LLL row and cap eight (twice the native LLL bound). The computed \(\max_\sigma\alpha_\sigma/w_\sigma\) is below \(3.263<d/2\) and \(\Delta=8\). The first five light labels visited fall into two actual keys. A four-label bucket produces a native word of energy four at the first pair test. This gives a ground word on that input; the bucket argument itself guarantees only energy at most eight there.

Where an exact lower-field affine-ball feasibility routine is available, labels can be streamed output-sensitively through \(S\)-ideal cosets. For \(m\ge2\), refine by \((1-Y)^jJ\), branching twice at each level. A precision with \(2^j NJ\) strictly larger than the norm of every possible nonzero difference separates all labels. A computable bound under a squared norm \(Q_w\le T\) is
\[
 |N_F(c-c')|\le (4T)^{m/2}/\sqrt{\prod_\sigma w_\sigma},
\]
by the triangle inequality and arithmetic-geometric mean. At most \(O((1+L)j)\) lower feasibility queries suffice to visit the first \(L\) outputs or establish exhaustion. For an individual terminal coset known occupied, a routine supplying one point gives its label; alternatively once the modulus exceeds all coordinate diameters one can decode by lattice basis and interval arithmetic, or continue to a power of \((1-Y)\) whose ideal lies in \(2^h S\) with \(2^h\) larger than twice every coefficient bound. Rational positive invariant weights permit these feasibility calls with the usual rational-metric input. This conditional cost includes empty-subtree checks.

## How a two-slot affine call descends

More generally let a shifted integral or fractional ideal \(x+A\subseteq K\) have an invariant squared norm given by totally positive \(\beta\in K^+\), in the convention \(q_\beta(f)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(\beta f\bar f)\). For \(d=2\) any nonzero input \(G\) gives \(J=\operatorname{slot}_0(GA)=\operatorname{slot}_0(XGA)\). Rotation invariance of the homogeneous ideal \(A\) proves the equality, while the two affine centers can differ. Choose positive weights \(w_\sigma\le\min_{\rho^2=\sigma Y}\rho(\beta)/|G(\rho)|^2\); a rational field choice is \(w=(\operatorname{Tr}_{K/F}(G\bar G/\beta))^{-1}\). The joint contraction \(\sum_k Q_w(c_k)\le q_\beta(f)\) again pays for at least one of the two shifted lower-ideal queries at half the cap.

For an attained reading, HNF gives a lift \(f_0\) and an affine parameterization \(f_0+uZ\), with \(0\ne u\in K\) and \(Z\) an \(F\)-fractional ideal. In fact the equation is \(F\)-linear of codimension one, and its homogeneous integral kernel is \(S\)-stable. On this line put
\[
 a=\tfrac12\operatorname{Tr}_{K/F}(\beta u\bar u),\qquad
 r=\frac{\operatorname{Tr}_{K/F}(\beta f_0\bar u)}{2a}.
\]
The exact identity \(q_\beta(f_0+uz)=q_a(z+r)+q_\beta(f_0)-q_a(r)\) prices the remaining branch as a shifted lower-ideal problem in the original metric. Its constant is nonnegative by orthogonal projection. Empty or incompatible HNF sections are discarded. This rule handles affine subcalls without searching for a homogeneous native zero or discarding the original metric. If all the visited light lists have at most \(L\) members, at most \((2+2L)^{\log_2 n}\) terminal calls arise in this direct recursion, counting both calls that generate lists and calls that check individual affine sections. Polynomial-bit arithmetic at the visited nodes and the bound on those lists remain separate requirements for a quasipolynomial theorem.

## Acquiring a joint axis before selecting a label

One can replace the constant-slot lift by any nonzero integral multiplier \(t\in R\). Comparing the same bucket keys still works, since \(GP\) is an ideal and \(t(c-c')\in GP\). The axis metric is now
\[
 \alpha^t_\sigma=\frac1d\sum_{\rho^d=\sigma Y}\left|t(\rho)/G(\rho)\right|^2 .
\]
One may also use the smaller bucket quotient \(J/(J\cap(GP:t))\). If \(2\alpha^t_\sigma\le d\,w_\sigma\) for every \(\sigma\), the bounded-occupancy or short-difference alternative applies, and its nonzero physical witness is \(t(c-c')/G\).

Every individual \(t\) satisfying the inequality is discoverable from the input. With \(w_\sigma=M_\sigma^{-2}\),
\[
 \sum_{\rho^d=\sigma Y}|t(\rho)|^2
 \le M_\sigma^2\sum_{\rho^d=\sigma Y}|t(\rho)/G(\rho)|^2
 \le d^2/2 .
\]
Adding over the lower embeddings proves \(q(t)\le d/2\). Enumerate this coefficient ball and check the \(m\) inequalities. There are \(n^{O(d)}\) candidates, since one needs at most \(\sum|t_i|\le q(t)\) signed unit tokens. At equality \(q(t)=d/2\), every inequality must be tight. All embeddings of \(t\ne0\) are nonzero, so \(|G(\rho)|\) must be constant in every fiber. For \(d=2\) the only possible multipliers are signed monomials. For \(d=4\) a nonmonomial costs at least two and forces fiberwise equality, which already makes the ordinary axis qualify.

A common HNF key also allows mixtures. Given a finite input menu, find nonnegative \(\lambda_t\) summing to one with \(2\sum_t\lambda_t\alpha^t_\sigma\le d\,w_\sigma\). Conservative rational enclosures suffice to certify strict feasibility. Use the averaged squared metric on each bucket. For a qualifying pair, some actual multiplier in the menu gives original cost at most \(B\); test the members directly. This uses the single original quotient of size \(D\). The individual cap on \(q(t)\) above holds for a single qualifying multiplier. A feasible mixture only forces the corresponding bound on its average coefficient energy. In particular, for \(d=2\) all of its positively weighted members must still be signed monomials.

For a finite control take \(n=16,p=47809,\omega=21588,d=8\). The sixth row of the complementary LLL basis has \(NI=1\), \(\Delta=97\), and ordinary distortion \(8.210110>4\). This row was selected in an exploratory donor search. Its squared embedding magnitudes vary in a fiber, so no candidate of squared energy four can qualify. The replay checks all 451 signed patterns of energy one to three with a positive coefficient at position zero. Every candidate in this range becomes such a pattern after a signed rotation. Exactly two patterns pass; \(t=1+X^5\) gives distortion \(3.938724<4\). Thus the original bucket width certificate applies with a direction mixing different conductor slots. This test establishes acquisition of the direction. At cap eight these five actual Gaussian output labels occupy separate buckets. The direction test alone supplies no collision or global complexity bound.

## A quantitative margin for the bucket bound

Suppose the \(N\) distinct points in a bucket lie in a ball of squared radius \((1+\epsilon)B/2\) under the chosen axis metric or a common mixture, for \(0<\epsilon<1\). If every pair has squared distance greater than \(B\), center the points at the ball center and normalize each to unit length. A point at the center cannot coexist with another point, since the radius is less than \(\sqrt B\). For two original radii \(r,s>0\), the normalized off-diagonal inner product satisfies
\[
 t_{ij}<\frac{r^2+s^2-B}{2rs}\le\frac{\epsilon}{1+\epsilon}.
\]
The middle expression increases with each radius, since \(r^2,s^2<B\). The space has real dimension \(m\), including for a positive mixture of squared norms on the same \(F\)-coordinate.

For any integer \(k\ge1\), the sum of all \(t_{ij}^{2k-1}\) is nonnegative, being the squared norm of a sum of tensors. Thus \(\sum_{t_{ij}<0}|t_{ij}|^{2k-1}\le N+N^2\epsilon^{2k-1}\). The Gram matrix of the \(k\)-th tensor powers has squared Frobenius norm at most \(2N+2N^2\epsilon^{2k-1}\), trace \(N\), and rank at most \(D_k=\binom{m+k-1}{k}\). Rank times squared Frobenius norm bounds squared trace. Consequently
\[
 2D_k\epsilon^{2k-1}\le\tfrac12 \quad\Longrightarrow\quad N\le 4D_k .
\]
This numerical condition can be checked on the input. When \(\epsilon=O((\log n)^C/\sqrt m)\) and \(m\) grows polynomially in \(n\), take \(k=O(m\epsilon^2+\log(2m))\) with a sufficiently large constant. Indeed, for \(\eta=\max(\epsilon,m^{-1/2})\), use \(D_k\le(e(m+k)/k)^k\) and choose \(k\ge4e m\eta^2+\log_2(8/\eta)\). Eventually \(e\eta^2\le1/4\), so \(D_k\eta^{2k}\le2^{-k}\). The bucket cap \(4D_k\) is then quasipolynomial. Its radius hypothesis follows from \(\max_\sigma 2\alpha^t_\sigma/(d w_\sigma)\le1+\epsilon\); the analogous mixture test is linear in the weights. This also gives \(d=2\) a positive tolerance for unequal upper embedding magnitudes. The residual HNF index and lower-field output costs still enter the total work.
