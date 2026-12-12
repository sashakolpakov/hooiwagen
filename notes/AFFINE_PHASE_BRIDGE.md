# Tensor phase states for a single cyclotomic congruence

Let \(n=2m\) be a power of two, \(m\ge2\), \(2^{n/4}\le p<2^{n/4+1}\) prime, and \(\omega\in\mathbb F_p^\times\) have order \(2n\). Write \(h_j=\omega^j\), \(g(x)=\sum_{j<n}x_jh_j\), \(I=\ker g\subset\mathbb Z^n\), and \(q(x)=\sum_jx_j^2\). There are two different resource bounds on this rank-one test.

1. For any \(c\in\mathbb F_p\), a quantum algorithm prepares the uniform superposition of words \(j_1,\ldots,j_T\) with \(\sum_\ell h_{j_\ell}=c\), to norm error \(\varepsilon\), in quasipolynomial time for a chosen \(T=O(n^2+n\log(1/\varepsilon))\). This includes the cost of enforcing the equation. With \(T=Cn^2\) and \(C\) sufficiently large, its centered coefficient vector has expected squared length asymptotic to \(T\).
2. Exact search for a shortest vector of \(I\), with success probability at least \(2/3\), takes at most \(2^{0.215n+o(n)}\operatorname{poly}(S)\) quantum gates and polynomial space. A uniform distribution on two compatible short words also gives an inverse-polynomial probability of a vector in the guaranteed search radius. Its efficient preparation, and concentration at the exact minimum, are open.

Here \(S\) is the input bit length. The state preparation uses the released determinant-scale quantum list decoder. The exact search bound below uses only reversible integer arithmetic and quantum search.

Allowing exponential memory, a classical randomized algorithm subsequently lowers the total time exponent to \(0.1814\) by joining multiple representations of the same minimum. [Four-list search](REPRESENTATION_JOIN.md)

## Recovering a phase label

Put \(e_p(x)=\exp(2\pi i x/p)\) and \(\psi_t=n^{-1/2}\sum_{j<n}e_p(th_j)|j\rangle\). Given independent copies with the same unknown \(t\), measure \(k=\lfloor j/2\rfloor\). This gives uniform \(k<m\) and a qubit with relative phase \(e_p(u\alpha^k)\), where \(u=t(\omega-1)\) and \(\alpha=\omega^2\). The two Pauli measurements \(X,Y\) estimate cosine and sine. Take separate batches, keeping \(N\) observations per coordinate and observable. Conditional on the labels, the errors of the \(2m\) means are independent and satisfy \(\mathbb E e^{s e_i}\le e^{s^2/(2N)}\). Gaussian integration and independence give
\[
 \mathbb E e^{N\|e\|^2/4}\le 2^m .
\]
Taking \(N=C_1(m+\log(1/\delta))\) makes \(\|e\|\le1/256\) except with probability at most \(\delta/3\). A cap of \(C_2mN\) copies suffices for all the prescribed counts by the binomial tail bound. Round the estimated circular phases to rationals with error at most \(1/(256\sqrt m)\) per entry. The argument map divided by \(2\pi\) is Lipschitz with constant at most one on the local balls of radius \(1/256\) about unit vectors. Thus, after integer shifts at wrap points, the rational target is within \(1/64\) of the true phase vector.

That vector belongs to the fractional ideal
\[
 D=\mathbb Z^m+\tfrac1p\mathbb Z(1,\alpha,\ldots,\alpha^{m-1}).
\]
The entries \(\alpha^j\) in this notation are integer representatives. Negacyclic rotation acts on the added generator by \(\alpha^{-1}\bmod p\). The unique first Harder–Narasimhan subspace is invariant under this rotation, which is irreducible over \(\mathbb Q\). Hence \(D\) is semistable and its minimum normalized determinant is \(p^{-1/m}>1/2\). List decoding with \(\gamma=3\) recovers the unique nearby \(z\in D\). Scale lattice and target by \(p\) for integral lattice input. Repetition bounds the decoder failure, and \(t=(p z_0)/(\omega-1)\bmod p\). All computations use polynomial bit length. [Released Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

## Enforcing the prescribed sum

Prepare \(p^{-1/2}\sum_t e_p(-ct)|t\rangle|\psi_t\rangle^{\otimes T}\) by controlled modular arithmetic. Defer the decoder measurements, copy its answer and reverse the computation. On each \(t\) the resulting map \(U\) differs by norm at most \(2\sqrt\delta\) from attaching the label \(t\) to the intact samples. Subtract that answer from the original label and apply \(U^\dagger\). Before the subtraction the original labels are mutually orthogonal. After erasure, Cauchy–Schwarz over the \(p\) branches bounds the total norm error by \(2(1+\sqrt p)\sqrt\delta\). Choose \(\delta=O(\varepsilon^2/p)\) and allocate gate approximation errors within the remaining budget. The ideal expression, before normalization, is
\[
 p^{-1/2}\sum_t e_p(-ct)|\psi_t\rangle^{\otimes T}
 =\sqrt{p/n^T}\sum_{\sum h_{j_\ell}=c}|j_1,\ldots,j_T\rangle .
\]
For a direct normalization check put \(\phi(t)=n^{-1}\sum_j e_p(th_j)\), and let \(P_T(c)\) denote the probability of the sum under independent uniform letters. For \(t\ne0\), the centered adjacent phase differences give a nonzero point of \(D\). Its length is at least \(p^{-1/m}\) by semistability. The chord bound \(|e^{2\pi ix}-1|\ge4|x|\) for \(|x|\le1/2\) therefore gives
\[
 16p^{-2/m}\le\sum_{k<m}|e_p(th_{2k+1})-e_p(th_{2k})|^2
 \le 2n(1-|\phi(t)|^2).
\]
Thus \(|\phi(t)|\le e^{-1/n}\), and Fourier inversion gives \(|pP_T(c)-1|\le\eta_T=(p-1)e^{-T/n}\). Taking the stated \(T\) with sufficiently large constants controls normalization at every \(c\). Computing the phases, the uniformly controlled label erasure, and the decoder repetitions all fit the stated quasipolynomial cost.

## Energy after measurement

Choose \(T\) divisible by \(n\). Let \(N_j\) count letter \(j\). To obtain syndrome \(b\), prescribe \(c=b+(T/n)\sum_jh_j\) and set \(X=N-(T/n)\mathbf1\). In particular \(\sum_j X_j=0\). Counting pairs of equal letters gives
\[
 \mathbb E[q(X)\mid S_T=c]
 =T-T^2/n+\frac{T(T-1)}{n^2}\sum_{j<n}
                  \frac{P_{T-2}(c-2h_j)}{P_T(c)} .
\]
Its distance from \(T(1-1/n)\) is at most \(T(T-1)(\eta_T+\eta_{T-2})/[n(1-\eta_T)]\) for \(\eta_T<1\). At fixed sufficiently large \(T/n^2=C\), this certifies a representative of squared length \(O(n^2)\) with constant probability under the implemented sampler at small fixed error.

For fixed \(A>0\) and any shift \(w\) chosen independently of the word within its syndrome, the **ideal** law satisfies
\[
 \Pr[q(N-w)\le An\mid S_T=c]
 \ \le\ \exp\bigl(-\tfrac n2\log n+O_{A,C}(n)\bigr).
\]
Indeed the largest unconditioned multinomial atom is at the balanced counts. Stirling bounds it by \(e^{1/(12T)}\sqrt n(2\pi T/n)^{-(n-1)/2}\). The shifted ball has at most \(e^{An}(1+\sqrt\pi)^n\) integer points by summing \(e^{An-q(N-w)}\), and conditioning costs at most \(p/(1-\eta_T)\). For norm error \(\varepsilon\), an event of ideal probability \(a\) has implemented probability at most \((\sqrt a+\varepsilon)^2\). This estimate concerns the measured words with a fixed recentering.

## An exact search bound and the shorter distribution

Let \(r\) be the least integer with \(K=2^r\binom nr\ge2(n+1)p\), for sufficiently large \(n\), and take all signed coefficient words of weight \(r\). Among \(n+2\) distinct vectors in one syndrome some pair has nonnegative inner product. Otherwise an affine dependence would equate two positive combinations of disjoint sets with negative mutual inner product, contradicting the nonnegative squared norm of their common value. Their nonzero difference lies in \(I\) and has squared length at most \(2r\). Stirling gives \(r/n\to\delta\), where \(H_2(\delta)+\delta=1/4\) and \(0<\delta<0.03435\).

For \(z=1/27\), the number of integer vectors of energy at most \(2r\) is at most \(z^{-2r}(1+2z/(1-z^3))^n\), by the one-dimensional theta series. Enumerate this ball reversibly by unranking with the integer suffix counts \(C_{j,b}=\sum_{s^2\le b}C_{j-1,b-s^2}\), \(C_{0,b}=1\) for \(b\ge0\). Use bounded-error quantum search with an unknown number of marked elements. Mark precisely the nonzero vectors in \(I\) of squared length at most the current threshold. Binary search and a final witness search, each amplified to total error below \(1/3\), cost the square root of the ball size times a polynomial. The binary exponent divided by \(n\) is bounded by
\[
 \delta\log_2 27+\tfrac12\log_2\bigl(1+2z/(1-z^3)\bigr)<0.215.
\]
For bounded exceptional \(n\) use finite exhaustive search. This gives the asserted **total exact-SVP bound** on the one-prime family.

The scalar action gives a further saving in this exact search. Set \(B=2r\), choose the largest dyadic \(m\mid n\) with \((9B)^m\le p^2\), and put \(d=n/m\). For every witness of energy \(E\le b\le B\), a scalar rotation moves a block of energy at least \(E/d\) into the last block position. The remaining \(n-m\) coefficients \(u\) then have \(q(u)\le\lfloor(1-1/d)b\rfloor\). Conversely, from any such \(u\) compute the unique residue required of the last block. The rank-one child decoder returns its unique representative of squared length at most \(B\), if one exists. Verify the full syndrome, nonzero flag and energy at most \(b\). This test covers a witness whenever one exists at \(b\), including the case of a zero free part. [Unique block decoder](SPLIT_PRIME_DESCENT.md#the-single-forbidden-root-as-a-sum-of-logarithmically-many-residues)

Put \(\Theta(z)=\sum_{a\in\mathbb Z}z^{a^2}\). The resulting total gate bound is
\[
 \exp(\operatorname{polylog} S)\,
 \left[z^{-B/2}\Theta(z)^{n/2}\right]^{1-m/n}.
\]
Unrank the smaller coefficient ball, keep its index as a control, and amplify the decoder before copying and reversing its output. There are at most \(e^{O(n)}\) Grover queries, so \(O(n)\) precision bits in the per-query failure bound suffice by the hybrid inequality. For polynomial-size encodings, the saving in the displayed ball bound is \(\exp(\Omega(n/\log n))\) even after charging for the quantum decoder, since \(m=\Theta(n/\log n)\). There are still exponentially many free assignments in the bound, with the same leading exponent.

There is a quantitative target for a faster conditioning algorithm at the same radius. Choose two independent uniform signed weight-\(r\) words \(A,B\) and condition on \(g(A)=g(B)\). Within each bucket, the graph joining pairs with negative inner product has clique number at most \(n+1\), by the affine-dependence proof. Turán's theorem bounds its edge density, counted on ordered pairs including the diagonal, by \(1-1/(n+1)\). The conditioned probability of \(A=B\) is at most \(p/K\), since the sum of squared bucket sizes is at least \(K^2/p\). Consequently
\[
 \Pr[0<q(A-B)\le2r\mid g(A)=g(B)]
 \ge \frac1{n+1}-\frac pK\ge\frac1{2(n+1)} .
\]
The exact collision mean on this distribution is at most \(2r\). Indeed, for each bucket \(C\) the total squared distance of its ordered pairs equals \(2|C|\sum_{a\in C}q(a)-2q(\sum_{a\in C}a)\). Lean verifies this identity and the mean bound after normalization by \(\sum_C|C|^2\). Differences of two weight-\(r\) signed words have even squared length, so the probability bound at \(2r\) can hold even when a minimum has odd squared length. [Lean proof](../formalization/AffinePhaseBridge.lean)

## A linear-length target that includes every minimum

For sufficiently large dyadic \(n\), take \(T=3n/8\) independent steps in \(\mathbb Z^n\). A step is zero with probability \(1/2\), and is each of the \(2n\) signed coordinate units with probability \(1/(4n)\). Write \(X\) for the sum. The distribution conditioned on \(g(X)=0\) satisfies
\[
 \Pr[0<q(X)\le n/4+1\mid g(X)=0]\ \ge\ 1/4-e^{-\Omega(n)} .
\]
Moreover it assigns positive mass to every minimum of \(I\). Indeed every integral \(x\) with \(q(x)\le n/4+1\) has \(\|x\|_1\le q(x)\le T\), and zeros pad its signed representation to length \(T\).

For a character \(t\), put \(\theta_j=2\pi th_j/p\), \(\psi=n^{-1}\sum_j\cos\theta_j\) and \(\phi=(1+\psi)/2\). Then \(0\le\phi\le1\) and \(P=\Pr[g(X)=0]=p^{-1}\sum_t\phi^T\ge 1/p\). Expand \(q(X)\) into diagonal energies and ordered cross terms in the Fourier sum for \(P\,\mathbb E[q(X)\mid g(X)=0]\). Per character the summand is
\[
 T\,(\psi/2)\phi^{T-1}
 -\frac{T(T-1)}{4n^2}\phi^{T-2}\sum_j\sin^2\theta_j
 \ \le\ (T/2)\phi^T .
\]
Here \(\psi\le\phi\). Thus the conditional mean is at most \(T/2\). If the integer sum is exactly zero, its nonzero steps admit a pairing of opposite units. Choosing their \(2s\) positions and bounding by all pairings gives
\[
 \Pr[X=0]\le 2^{-T}\sum_s \binom T{2s}\frac{(2s-1)!!}{(2n)^s}
 \le 2^{-T}e^{T^2/(4n)}.
\]
Multiplying by \(p\) bounds the conditional zero mass by \(e^{-\Omega(n)}\) at the stated \(T\). Markov's inequality gives the window probability. The long-word preparation derives its efficiency from label recovery with \(O(n^2)\) copies. Preparing this linear-length conditional law efficiently and obtaining sufficient mass at the **exact** minimum are two distinct open steps.
