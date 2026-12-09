# Fixed coefficient-template quartic catalogues can miss the energy radius

Analytical audit note, 9 December 2026. No mathematical program or numerical experiment was performed for this analytical audit. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS. The theorem concerns an explicitly specified coordinate-dual basis and coefficient-template bank. It does not concern every possible Gram-adapted basis acquisition.

## 1. Statement and the actual bank being tested

Let \(n\) tend through dyadic integers, \(R_n=\mathbb Z[X]/(X^n+1)\), \(Jx=Xx\) in the ordinary coefficient basis \(e_0,\ldots,e_{n-1}\), and \(\eta=J^{n/4}\). Fix constants \(a,C>0\). Before choosing a metric, fix any deterministic set \(\Gamma_n\subset\mathbb Q^n\) of at most \(n^a\) coefficient vectors, with polynomial written heights, and put \(k_n=\lfloor C\log n\rfloor\). The vectors in \(\Gamma_n\) may be dense; no support restriction is required.

For all sufficiently large \(n\), there is a rational positive \(J\)-invariant Gram \(H\), with \(O(\log n)\)-bit entries and diagonal exactly one, having all of the following properties. Its complete first shell in \(R_n\) is \(\{\pm e_l\}\), with minimum \(\mu=1\). Put \(N=\lceil n^{1/4}\rceil\), \(g=(\det H)^{1/n}\), and use the actual ordinary dual basis \(v_j=H^{-1}e_j\). Then
\[
 g<\frac{3}{2\sqrt N},\qquad
 \|v_j\|_H^2\le\frac{N}{.99},\qquad
 \frac{\mu}{g}>\frac23\sqrt N.                              \tag{1}
\]
For every tuple of at most \(k_n\) rows \(y_p=H^{-1}p\), \(p\in\Gamma_n\), and every minimum \(w\) on which those quartic rows jointly take value \(1\), let \(t\) be the continuous original-metric center of their joint unit fiber. Then
\[
                         q_H(w-t)>\frac3{10}.                \tag{2}
\]
In particular these tuples miss the original completion radius \(s/\gamma^2\) for every \(\gamma\ge1\), once \(n\) is large, because the squared first-filtration scale \(s\) is at most the squared determinant scale \(g\). The proof actually bounds residuals for any attained target tuple, not only unit targets.

This applies to the concrete unit catalogue and its sparse-five augmentation with \(B=1\), width bound \(R_0=n\), and basis \(v_j=H^{-1}e_j\). Fix any deterministic small-bias implementation in the original unit catalogue. Its coefficient guesses, pivot corrections and the sparse-five additions depend only on \(n,R_0\), not on the unknown matrix of a particular minimum. They give a polynomial-size set \(\Gamma_n\) before \(H\) is chosen. Moreover
\[
 \langle x,\eta^i H^{-1}p\rangle_H=x^{\mathsf T}\eta^i p,       \tag{3}
\]
since \(H\) commutes with \(J\). Thus every actual reading and its integral-image/surjectivity test are independent of \(H\) in coefficient coordinates. The theorem may be applied to all unfiltered templates, which only strengthens the conclusion. The basis is acquired from the written \(H\) by ordinary rational inversion, and (1) verifies the required width. No unspecified frame routine is asserted to return this basis.

## 2. Balanced Fourier signs and simultaneous subspace avoidance

Let \(m=n/2\), and let \(P_1,\ldots,P_m\) be the real coefficient-Euclidean orthogonal projections onto the conjugate Fourier planes of \(J\). Each has rank two, \((P_j)_{ll}=2/n\), and \(|(P_j)_{uv}|\le2/n\). Choose signs \(\varepsilon_j\in\{\pm1\}\) with exactly \(m/2\) of each sign, and put \(A=\sum_j\varepsilon_jP_j\). Then \(A\) is symmetric, commutes with \(J\), satisfies \(A^2=I\), and has diagonal zero. Each eigenvalue \(+1,-1\) has multiplicity \(n/2\).

The following probability argument first uses independent signs. For each fixed \(l\), the vectors \(P_je_l\) are mutually orthogonal and have squared norm \(2/n\). Thus for any Euclidean unit vector \(u\), the random variable \(\langle u,Ae_l\rangle\) is a signed sum with squared coefficient sum at most \(2/n\). The elementary bound \(\cosh z\le e^{z^2/2}\), followed by the exponential Markov bound, gives
\[
 \Pr\{|\langle u,Ae_l\rangle|\ge b\}\le2e^{-nb^2/4}.           \tag{4}
\]
For a fixed \(d\)-dimensional subspace \(W\), take a \(1/2\)-net of its unit sphere of size at most \(5^d\); the usual disjoint-ball volume argument proves this size bound. If the projection of \(Ae_l\) onto \(W\) has norm greater than \(3/5\), some net vector has inner product of magnitude greater than \(3/10\). Consequently that event has probability at most \(2\cdot5^d e^{-9n/400}\).

For each template subset \(\mathcal S\) of size at most \(k_n\), form the fixed real space
\[
 P_{\mathcal S}=\operatorname{span}_{\mathbb R}
       \{\eta^ip:p\in\mathcal S,\ 0\le i<4\},\qquad
 W_{\mathcal S,l}=P_{\mathcal S}+\mathbb R e_l.
\]
Its dimension is at most \(4k_n+1\). There are at most \(n(k_n+1)(n^a+1)^{k_n}\) such spaces. A union bound in (4) shows that the probability of any projection norm exceeding \(3/5\) is \(\exp(-\Omega(n))\). Since \(\|Ae_l\|_2=1\), outside this exceptional event
\[
 \operatorname{dist}_2(Ae_l,W_{\mathcal S,l})\ge4/5
                   \quad\hbox{for every \(\mathcal S,l\)}.    \tag{5}
\]
All these spaces were fixed before drawing the signs. This is where metric-dependent coefficient-template generation would invalidate the argument.

For a matrix entry \(A_{uv}\), its signed coefficients have squared sum at most \(2/n\) as well. The same estimate gives
\[
 \Pr\{|A_{uv}|>1/(16N)\}\le2e^{-n/(1024N^2)}.
\]
The union over \(n^2\) entries tends to zero. Conditioning on exactly balanced signs multiplies either failure probability by at most \(m+1\): the central binomial coefficient is the largest of the \(m+1\) coefficients whose sum is \(2^m\). Thus balanced choices satisfying (5) and \(\max|A_{uv}|\le1/(16N)\) exist, indeed with probability tending to one. The latter failure is \(\exp(-\Omega(\sqrt n))\) up to polynomial factors; no isotropic model for an unknown minimum is assumed.

## 3. Rational metric and the complete primal and dual first shells

Write \(A=\sum_{j=0}^{n-1}a_jJ^j\). Symmetry means \(a_{n-j}=-a_j\), \(a_{n/2}=0\), and balance gives \(a_0=0\). Approximate the Fourier coefficients and round the independent coefficients to a common dyadic grid, with error at most \(1/(100nN^3)\) per coefficient, preserving these identities exactly. Call the resulting rational symmetric matrix \(A'\). Since every \(J^j\) has operator norm one,
\[
 \|A'-A\|_{\rm op}\le\delta:=1/(100N^3),\qquad
 A'_{ll}=0,\qquad \max_{u\ne v}|A'_{uv}|<1/(8N).
\]
Computing trigonometric constants to this absolute precision and dyadic rounding has polynomial bit cost; the final entries have \(O(\log n)\) bits. This statement is a construction description, not an executed numerical experiment. Put \(\lambda=1-1/N\), \(H_0=I+\lambda A\), and \(H=I+\lambda A'\). Both are symmetric and commute with \(J\). For \(N\ge100\),
\[
                 (.99/N)I\preceq H\prec2I.
\]
The same real Fourier planes diagonalize these matrices. At least \(n/2\) eigenvalues of \(H\) are at most \(1.01/N\), and all the others are less than two. Hence \(g\le\sqrt{2.02/N}<3/(2\sqrt N)\).

For \(x\in\mathbb Z^n\), let \(b=\|x\|_2^2\). If \(b\ge2N\), then \(q_H(x)\ge .99b/N>1\). If \(2\le b<2N\), integrality gives \(\|x\|_1\le b\), so the diagonal-one and off-diagonal bounds give
\[
 q_H(x)\ge b-\frac{b^2-b}{8N}>\frac34b>1.                    \tag{6}
\]
The vectors with \(b=1\) are exactly \(\pm e_l\), each of energy one. This proves the asserted complete first shell. Also \(q_H(v_j)=(H^{-1})_{jj}\le N/.99\), verifying the supplied dual frame and the width bound \(R_0=n\) on \(q_H\le1\). Each root word is primitive over \(\mathbb Z[\zeta_8]\), and the source has rank one over \(R_n\).

The finer rounding above also makes this dual frame an exact shortest cyclic orbit frame, not merely a bounded-width frame. Indeed, with \(t=(1-\lambda^2)^{-1}=N^2/(2N-1)\), one has \(H_0^{-1}=t(I-\lambda A)\). The resolvent identity gives \(\|H^{-1}-H_0^{-1}\|_{\rm op}<1/(99N)\). Every symmetric matrix commuting with \(J\) has constant diagonal, so write \(t'=(H^{-1})_{jj}\); then \(|t'-t|<1/(99N)\). Since \(\|I-\lambda A\|_{\rm op}<2\) and \(t\ge N/2\),
\[
 \big\|H^{-1}/t'-(I-\lambda A)\big\|_{\rm op}
 <\frac{6}{99N^2-2}<\frac1{16N^2}.
\]
Thus \(H^{-1}/t'\) has diagonal one, least eigenvalue at least \(.99/N\), and off-diagonal entries of magnitude at most \(1/(8N)\). Repeating (6) and its large-\(b\) case proves that the complete dual first shell is exactly \(\{\pm v_j\}\). These vectors form a basis, so all ordinary successive minima equal \(\sqrt{t'}\). Moreover \(v_j=J^jv_0\). A shortest cyclic orbit frame obtained from a shortest seed therefore differs only by a root rotation and sign. To cover every such frame, enlarge the template bank beforehand by its at most \(2n\) root rotations; this is still a fixed polynomial bank, and the preceding argument applies with a larger constant \(a\). This does not cover arbitrary metric-dependent reorderings or general changes of basis.

## 4. Actual fiber centers miss the required energy radius

The real normal space of the quartic rows indexed by \(\mathcal S\) is \(H^{-1}P_{\mathcal S}\). For any attained tuple of row values at \(w\), its continuous fiber is \(w+(H^{-1}P_{\mathcal S})^{\perp_H}\). Its closest point \(t\) is the \(H\)-orthogonal projection of \(w\) onto that normal space. For \(w=e_l\), therefore,
\[
\begin{split}
 q_H(w-t)
 &=\min_{p\in P_{\mathcal S}}(He_l-p)^{\mathsf T}H^{-1}(He_l-p)\\
 &\ge \frac{\operatorname{dist}_2(He_l,P_{\mathcal S})^2}
                 {\lambda_{\max}(H)}\\
 &\ge\frac{\lambda^2\big(4/5-\delta\big)^2}{2}>3/10
                   \qquad(N\ge100).                         \tag{7}
\end{split}
\]
For the final inequality, project onto \((P_{\mathcal S}+\mathbb R e_l)^\perp\). This removes the \(e_l\) term in \(He_l=e_l+\lambda Ae_l+\lambda(A'-A)e_l\); (5) bounds the first remaining term and the operator rounding bound controls the second. The same calculation holds for \(-e_l\). It applies whether the selected rows are independent or redundant, and whether their attained values are units or something else. In particular it proves (2) for every joint unit fiber containing a minimum.

Since the first-filtration squared scale is at most \(g\), the useful completion criterion \(\mu-q_H(t)\le s/\gamma^2\), \(\gamma\ge1\), fails for every such tuple when \(n\) is sufficiently large. More generally every fixed normalized radius \(C_0g\), with fixed \(C_0>0\), eventually lies below the residual in (7). This is a failure of that radius criterion, not an assertion that these fibers cannot be solved by an arbitrary exact completion procedure. Selecting, volume-sampling or applying RANSAC to tuples within this bank cannot change the conclusion because every permitted tuple has been included.

Multiplying \(H\) by a common positive denominator makes the Gram integral if that interface is required. The minimum, squared determinant scale and residual all scale by the same factor. The dual vectors scale inversely, while the cap bound scales directly, so their width products and the coefficient reading maps (3) remain unchanged. Thus this normalization does not remove either the growing ratio \(\mu/g\) or the radius failure.

## 5. Acquisition cost, prior credit and limits

All bounds above are analytical. They also describe an optional expected-quasipolynomial constructor: sample exactly balanced signs, perform the stated rational rounding, and verify the rational spectral/incoherence bounds, the primal and normalized-dual first-shell certificates, and (7) for all axes and all at most \(k_n\)-row template subsets. Each residual is a rational least-squares computation after removing dependent columns. The number of subsets is \(\exp(O(\log^2n))\). Exact rational positive-definiteness and eigenvalue-count tests certify the displayed spectral bounds in polynomial bit cost; one may additionally test \(\det H<(9/(4N))^{n/2}\) by rational arithmetic. Thus no transcendental acceptance decision is required. The preceding probability estimates give success tending to one. All failed draws and all tuples are charged. With polynomial template heights, the arithmetic has a fixed polynomial exponent in the original written bit height. No such sampling or mathematical verification program was executed for this note.

The balanced hot/cold Fourier metric, rational symmetric-negacyclic rounding, and a union bound against precommitted sparse candidate banks already occur in [DENSE_FIRST_WALL_FRACTIONS.md](../dyadic-single-row/DENSE_FIRST_WALL_FRACTIONS.md), SHA-256 `95c5aba4a5233dd481f262b12b40afe9d5416b3e936b72486e50efb631b0538b`. The final intrinsic-dictionary discussion in [UNKNOWN_FOLDED_WORD_RELATIONS.md](../dyadic-single-row/UNKNOWN_FOLDED_WORD_RELATIONS.md), SHA-256 `4ddc3f6cffa3dbdebbe609dc7f9513eb9c98327acd3c1d75027799d6682480b6`, makes the corresponding precommitted-bank scope explicit. Exact rational diagonal-one invariant metrics preserving the complete root first shell are also treated in [SHORTEST_ORBIT_HARMONIC_MASS.md](../dyadic-single-row/SHORTEST_ORBIT_HARMONIC_MASS.md), SHA-256 `f3e23e58e5bf2887e899b3388ae47543d9e4a0a465da242fe6fbe1581514df7a`. Those mechanisms are reused here; the complete proof needed for this particular statement is reproduced above. The present mild cold scale and incoherence retain the root first shell while the subspace-net estimate controls the actual unit-row fiber centers.

The bank interface is [QUARTIC_UNIT_READING.md](../dyadic-single-row/QUARTIC_UNIT_READING.md), SHA-256 `f04df0b82849b86de19c7aa5fa33a7b17569954ebb5d191049746eaa647a8b0d`, together with the published [sparse-five construction](INDEPENDENT_QUARTIC_UNIT_ROW_CATALOGUES.md), SHA-256 `67cb2c7cdbb8dde3211f0aa228bb14421fd283aef1524d1a3e3b054123331790`. The original residual target and the distinction between independent rows and approximation are recorded in the [approximation-criterion companion](QUARTIC_UNIT_ROW_SPARSE_APPROXIMATION_CRITERION.md), whose reviewed private predecessor has SHA-256 `57b8b752b963c43f209ddc7cd158f633796fde02c977f7ab0d5b3ab8df039923`. These references identify prior constructions and the exact tested interface; no unproved property of them supplies the Fourier inequalities.

The conclusion concerns fixed coefficient templates used with the specified acquired coordinate-dual frame, even when that frame must be an exact shortest cyclic orbit frame. It does not constrain templates generated from the full Gram, arbitrary metric-adaptive noncyclic frames, primal-word-derived complementary rows, nonlinear equations obtained from the selected readings, or a completion method with a different justified radius. The examples are easy SVP inputs: the visible coordinate roots already attain the minimum. The point is that merely imposing a short or even shortest cyclic dual frame does not make this fixed-template augmentation an energy-covering bank.

Full analytical coverage through (7), Sections 1--5. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.
