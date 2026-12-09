# Exact character matching across an orthogonal glue

Alexander Kolpakov

Local research audit, 8 December 2026. This note records the independently checked consequences of the joint character-price proposal. The complete matching relaxation is exact. Its constraint separation is affordable on explicitly represented mixtures. Neither statement bounds the total cost of acquiring those mixtures or of the growing affine pricing problems. The unrestricted exact-SVP target remains open.

The general-modulus shifted-distance proposal and its signed-price construction came from the concurrent Socratic discussion; the primary write-up is [Adaptive glue orbit prices](ADAPTIVE_GLUE_ORBIT_PRICES.md). The binary completeness proof, sparse separator, compact-flat separator, and the rank/readout qualifications below were checked independently. No numerical experiments or published-manuscript changes were made for this audit.

## 1. Physical problem and the zero class

Let \(E=\mathbb Q(\eta)\) be a standard dyadic cyclotomic field of degree \(m\), with \(\eta^m=-1\), and let \(O=\mathbb Z[\eta]\). Two orthogonal arms have projected lattices \(T_i\), pure sublattices \(S_i\), and equivariant quotient maps
\[
                 \phi_i:T_i\longrightarrow C=T_i/S_i.
\]
Include the gluing sign in one identification, so compatible labels are equal. The physical quadratic forms \(q_i\) are invariant under multiplication by \(\eta\). Define
\[
 a_i(c)=\min\{q_i(z):z\in T_i\setminus\{0\},\ \phi_i(z)=c\}.
 \tag{1}
\]
In particular, \(a_i(0)=\mu(S_i)\), not zero. The parent minimum is
\[
 \min\left\{\mu(S_1),\mu(S_2),
                  \min_{c\in C}(a_1(c)+a_2(c))\right\}.
 \tag{2}
\]
Both arms in the last term are nonzero. A nonzero auxiliary pricing coordinate does not establish this condition.

For invariant real functions \(h_j\) on \(C\), the marginal LP minimizes
\[
          \sum_c p(c)a_1(c)+\sum_c q(c)a_2(c)
 \quad\text{subject to}\quad
          \mathbb E_p h_j=\mathbb E_q h_j,
 \tag{3}
\]
over probability measures \(p,q\). Root averaging preserves costs and feasibility. We therefore use invariant measures throughout. One can equivalently use explicit measures on nonzero physical arm words, pushing them to their labels; no class-cost table is then part of the input.

## 2. All binary linear Hamming features are complete

Suppose \(2C=0\), and write \(A=O/2O\). For an arbitrary binary linear functional \(\chi:C\to\mathbb F_2\), put
\[
 \ell_\chi(c)=\sum_{j=0}^{m-1}\chi(\eta^{-j}c)\eta^j\in A.
 \tag{4}
\]
This is \(A\)-linear: multiplication by \(\eta\) shifts its coefficients, and the wrap is valid because \(\eta^m=-1=1\) on \(C\). Conversely, the constant coefficient of an \(A\)-linear map is a binary functional, and (4) recovers the map. No freeness assumption on \(C\) is required.

For coefficient Hamming weight \(h_\chi(c)=\operatorname{wt}(\ell_\chi(c))\),
\[
 m-2h_\chi(c)=\sum_{j=0}^{m-1}(-1)^{\chi(\eta^{-j}c)}.
 \tag{5}
\]
For an invariant probability measure \(p\), with unnormalized Walsh transform
\(\widehat p(\chi)=\sum_c p(c)(-1)^{\chi(c)}\), this gives
\[
                  \mathbb E_p h_\chi
                  =\frac m2(1-\widehat p(\chi)).
 \tag{6}
\]
Consequently equality of **all** these Hamming expectations is equivalent to equality of the label distributions. The full LP (3) equals
\[
                        \min_c(a_1(c)+a_2(c)).
 \tag{7}
\]
Indeed, a common distribution has expected cost at least (7), and the uniform measure on the root orbit of a minimizing label attains it. Combining with the two pure candidates proves (2).

This answers the exponent-two case directly; a counterexample based only on unseen higher bits does not test this assertion. Matching full residue histograms is unnecessary here: the Hamming expectations already suffice.

Distinct dual root orbits give independent nonconstant functions modulo constants, because their Fourier supports are disjoint. Their number is at least \((|C|-1)/m\). This can be exponential. It is a dimension statement about representing all invariant distributions, not a proof that every physical instance needs exponentially many active prices.

## 3. A deterministic separator for explicit binary mixtures

Let \(\delta=p-q\ne0\) be the exactly merged, root-averaged signed label measure. Write labels in a binary basis of \(C\cong\mathbb F_2^d\). The support size is part of the price.

Choose the bits of a character successively. After a frequency prefix has been fixed, pair signed coefficients with the same remaining suffix and differing next label bit. The two choices for the next frequency bit replace each pair \((a,b)\) by \(a+b\) or \(a-b\). Their total squared norms satisfy
\[
                \|v_+\|_2^2+\|v_-\|_2^2=2\|v\|_2^2.
 \tag{8}
\]
Retain the larger. After \(d\) steps the surviving scalar is a Walsh coefficient with
\[
                    |\widehat\delta(\chi)|\ge\|\delta\|_2>0.
 \tag{9}
\]
By (6), the corresponding Hamming discrepancy is at least \(m\|\delta\|_2/2\). The support never grows in this descent. Exact rational arithmetic has polynomial bit cost in the written support, the module action, and the rational weights. Root averaging and writing the promoted map must also be charged; they are polynomial in these explicit data.

Thus finding **some** violated full-family constraint is affordable. Maximizing the discrepancy is not required. This does not bound the number of successive constraints or price the physical arm minimization needed between them.

## 4. Compact mixtures of binary affine flats

There is also an exact separator when
\[
           \delta=\sum_{i=1}^{t}w_i\operatorname{Unif}(a_i+U_i)
 \tag{10}
\]
is supplied by binary subspace bases, without expanding its supports. Root averaging gives at most \(mt\) such terms. Its Walsh transform is
\[
 \widehat\delta(\chi)=
       \sum_i w_i(-1)^{\chi(a_i)}
                        {\bf1}_{\chi\in U_i^\perp}.
 \tag{11}
\]
On any affine prefix set \(H\) of dual characters, the conditional second moment is a sum over pairs \(i,j\). Each term is a character sum on
\[
                        H\cap(U_i+U_j)^\perp.
\]
Binary Gaussian elimination finds this affine space. The character sum is either zero or its cardinality with a known sign. All conditional second moments are therefore exact rationals computable in polynomial time in \(mt,d\) and the input bits. Choose the better next frequency bit. Parseval gives the initial second moment \(\|\delta\|_2^2\), so this either certifies equality or produces (9).

This is a separator for the supplied compact measures. It does not provide their physical average costs or guarantee that optimization will maintain a small flat representation. The conditional Walsh-energy identity is the same mechanism as the earlier synchronized-transfer construction in [Guarded Walsh selection](../../GUARDED_WALSH_SELECTION.md); the flat representation makes those contractions elementary linear algebra.

## 5. Complete features for arbitrary finite exponent

The trivial glue group needs no matching features. Otherwise let \(M\ge2\) be the exponent of \(C\), written in binary, and define
\[
 g_M(t)=\operatorname{dist}(t,M\mathbb Z)^2,\qquad
 H_{\chi,a}(c)=\sum_{j=0}^{2m-1}g_M(\chi(\eta^jc)+a),
 \tag{12}
\]
where \(\chi\in\operatorname{Hom}(C,\mathbb Z/M)\) and \(a\in\mathbb Z/M\).

Translates of \(g_M\) span all nonconstant functions on \(\mathbb Z/M\). For the discrete second difference, if \(M=2h\),
\[
                 \Delta^2g_M=2-2M{\bf1}_{h};
\]
if \(M=2h+1\),
\[
                 \Delta^2g_M=2-M({\bf1}_{h}+{\bf1}_{h+1}).
\]
At every nontrivial Fourier frequency the numerator is nonzero. In the odd case the only possible extra zero would be the character value \(-1\), which does not occur. Thus every nonzero mass-zero histogram has a nonzero correlation with some translate.

For invariant \(\delta\), its discrepancy on (12) is \(2m\) times the corresponding correlation of the pushed-forward histogram under \(\chi\). If all discrepancies vanish, every additive Fourier coefficient of \(\delta\) vanishes. Hence the full family (12) again makes (3) exact.

## 6. Deterministic sparse separation at arbitrary binary-written modulus

The primary discussion supplies a deterministic improvement to the sparse separator. Write \(C=\bigoplus_j\mathbb Z/d_j\), with \(d_j\mid M\), and a character as \(\chi(w)=\sum_j(M/d_j)w_jx_j\pmod M\), initially with independent uniform \(x_j\in\mathbb Z/d_j\). For a nonzero signed measure \(\delta\) of explicit support size \(K\), use
\[
 \mathcal P=\mathbb E_\chi\|\chi_*\delta\|_2^2
      =\sum_{u,v}\delta(u)\delta(v)\Pr[\chi(u-v)=0].
 \tag{12a}
\]
This is strictly positive: if every pushed-forward histogram vanished, every additive Fourier coefficient of \(\delta\) would vanish.

Fix earlier character coordinates, restrict the current \(x_j\) to an integer interval \(I\subseteq[0,d_j-1]\), and leave later coordinates uniform on their full groups. For \(w=u-v\), write \(b_i=(M/d_i)w_i\), let \(p\) be the fixed prefix contribution, and put \(g=\gcd(M,b_{j+1},b_{j+2},\ldots)\). The later coordinates map uniformly onto \(g\mathbb Z/M\). Thus
\[
 \Pr[\chi(w)=0]=\frac{g}{M}\,
       \frac{\#\{x\in I:b_jx\equiv-p\pmod g\}}{|I|}.
 \tag{12b}
\]
Extended gcd rejects the congruence or gives one arithmetic progression, whose intersection with \(I\) is counted by floor operations. Summing over the \(K^2\) pairs gives the exact conditional potential, despite the signed summands. Bisect \(I\) and retain the larger conditional expectation. The parent is the length-weighted average of its children, so positivity survives. Finish each coordinate in turn. At the end the histogram is nonzero.

There are \(O(\sum_j\log(2d_j))\) bisection stages, each with \(O(K^2)\) exact gcd and progression-count work. A safe common denominator is \(M|I|\) times the square of a common weight denominator, giving polynomial bit cost. There is no factorization, random trial or modulus-sized scan. Extending this calculation to compact general-modulus affine-flat mixtures is a separate counting problem.

For comparison, the original randomized argument is also valid:

Suppose the nonzero signed measure \(\delta\) has explicit support size \(K\). Parseval and
\[
          |\widehat\delta(\chi)|\le\sqrt K\|\delta\|_2
\]
show that a uniformly random character has nonzero Fourier coefficient with probability at least \(1/K\). Uniform characters are sampled from the Smith presentation of \(C\). A nonzero coefficient implies a nonzero pushed-forward histogram. The latter is tested by sorting and adding rational masses; no arithmetic in a cyclotomic field of degree comparable to \(M\) is needed.

Once a nonzero histogram is obtained, form
\[
                         f(a)=\sum_t\delta_\chi(t)g_M(t+a).
\]
Each summand has one centered-square breakpoint in a period. Sorting the at most \(K\) integer or half-integer breakpoints gives polynomially many quadratic segments. Their quadratic coefficients cancel because the masses sum to zero, so the resulting segments are affine. Exact endpoint and integer tests find a shift with \(f(a)\ne0\), without scanning \(M\).

The randomized alternative needs at most \(K\) character trials in expectation; a prescribed \(O(K\log(1/\epsilon))\) trial budget has failure probability at most \(\epsilon\), with exhaustion flagged rather than treated as equality. The deterministic procedure above removes this random choice. Equality of explicitly listed measures is checked directly before either search. All work, including shift selection, is polynomial in the explicit support, the finite-module presentation and \(\log M\).

## 7. Promoting the character to actual ring tracks

For arbitrary \(M\), formula (4) with coefficients in \(\mathbb Z/M\) is still \(O\)-linear. This time the wrap uses \(\chi(-c)=-\chi(c)\). Write its coefficients as \(t_0,\ldots,t_{m-1}\), and put \(S=\sum_{j<m}\eta^j\). Then
\[
                  H_{\chi,a}(c)=
             \sum_{j<m}\bigl(g_M(t_j+a)+g_M(t_j-a)\bigr).
 \tag{13}
\]
A full signed-root orbit with an arbitrary shift therefore takes two positive coefficient-distance tracks, with centers \(\pm aS\). It is not generally one shifted track.

For a positive coefficient, a distance term is implemented by an auxiliary coordinate constrained modulo \(MO\), minimized in the coefficient metric. These are literal lattice congruences. A shifted congruence is affine. Nonzero physical-arm guards have to be enforced separately.

## 8. Converting negative prices to positive quadratic terms

For every real \(t\) and every \(M>0\),
\[
 g_M(t)+g_M(t+M/2)=M^2/8+\tfrac12 g_M(2t+M/2).
 \tag{14}
\]
Iterating its rearrangement gives, for \(k\ge1\),
\[
\begin{split}
 -g_M(t)={}&g_M(t+M/2)
       +\sum_{j=1}^{k-1}2^{-j}g_M(2^jt)
       -\frac{M^2}{4}(1-2^{-k})\\
       &\hspace{12mm}-2^{-k}g_M(2^kt+M/2).
\end{split}
 \tag{15}
\]
Dropping the last term is an **upper** approximation with error in
\([0,2^{-k}M^2/4]\). For an entire rationally priced bank, multiply this bound by the sum of the absolute negative prices, counting all coefficient positions. For \(s\) features (12), a valid bound is
\[
             \epsilon_k=2^{-k}\frac{M^2}{4}
                         (2m)\sum_{\lambda_i<0}|\lambda_i|.
 \tag{16}
\]

The original physical energy plus the original rational feature prices has a rational grade mesh \(\Delta>0\). Compute a common denominator of the actual grades. For example, a Gram denominator \(D_G\) and rational center denominator \(D_c\) give physical grade denominator dividing \(D_GD_c^2\). A price denominator multiplied by the squared denominator of its original shift bounds the corresponding modular-price grade denominator. The reciprocal of the least common multiple of these bounds is a safe \(\Delta\). Choosing \(\epsilon_k<\Delta\) ensures that every minimizer of the upper approximation is an exact minimizer of the original priced problem after repricing: an originally nonoptimal word costs at least \(F_{\min}+\Delta\), whereas an original optimum has approximated cost below that.

The required \(k\) has polynomial size in these written data. This is a reduction to positive definite **affine** lattice minimization of increased rank, not a polynomial-time algorithm for that minimization. Original ties may split.

For \(M=2^e\) and integral original readings, the expansion terminates exactly:
\[
 -g_M(t)=g_M(t+M/2)
             +\sum_{j=1}^{e-1}2^{-j}g_M(2^jt)-M^2/4.
 \tag{17}
\]
Here \(2^et\equiv0\pmod M\), so the remainder in (15) is constant. This formula preserves all ties. For odd \(M\), the half-shift is a rational affine center; the identity
\(4g_M(t+M/2)=g_{2M}(2t+M)\) clears it integrally.

## 9. Nonzero arms and the actual pricing rank

With \(s\) active prices, (13)--(16) use at most \(O(sk)\) extra \(E\)-tracks. Zero prices are omitted. A half-degree call of arm rank \(r_i\) can therefore have rank \(r_i+O(sk)\). Polynomial bit length of the prices and of \(k\) does not bound this rank by a fixed constant or make repeated degree descent quasipolynomial.

A finite priced incumbent bounds the physical energy, since the negative modular potentials are uniformly bounded. Clear denominators of finitely many \(E\)-linear readings jointly injecting the physical arm. A nonzero integral reading of squared coefficient norm at most \(U\) has \(\pi\)-valuation at most \((m/2)\log_2 U\). Enumerate a nonzero reading and its valuation, impose its nonzero residue modulo the next power of \(\pi=1-\eta\), and solve by HNF. There are polynomially many guards in the written data. They preserve the augmented rank. This is the existing [subspace-avoidance construction](JOINT_PROJECTED_SUBSPACE_AVOIDANCE.md), and still uses affine calls.

There is a separate index/rank tradeoff in the binary case. Compute the actual joint map
\[
                    L:C\longrightarrow (O/2)^s
\]
and its binary rank \(h\). Its image has exactly \(2^h\) readouts. Enumerate those, evaluate the signed feature price exactly, and solve the corresponding HNF affine fibers in the original arm rank. A zero readout still requires a nonzero physical word. This pays \(2^h\), using the actual image instead of the ambient \(2^{ms}\) count, but no uniform small bound on \(h\) has been proved.

## 10. Finite convergence and vector readout

At an exact relaxed solution, a violated feature cannot lie in the affine span of the previous features: their expectations already match. Adding such features therefore terminates after at most one less than the number of root orbits in \(C\). This is a finite bound, potentially exponential. All earlier pricing calls and their ranks remain part of the total cost.

For a fixed bank of \(s\) features, write the invariant LP with one variable per root orbit on each arm. A basic feasible solution has at most \(s+2\) occupied orbit atoms across the two marginals. Expanding them into individual label or physical-word representatives takes at most \(2m(s+2)\) terms. This is a support-existence statement about the finite label LP. Obtaining that solution still requires the actual physical column-pricing operation. In particular, a succession of small supports need not terminate in a small number of steps.

If an exact full-matching solution is returned as explicit measures on physical arm words, output extraction is polynomial in its written support. Rotate the supports, merge by glue label, and choose the cheapest actual compatible pair among the occupied common labels. A coupling with those marginals has expected physical cost equal to the LP objective, so some such pair costs no more. At the exact optimum it is a true mixed minimum. Compare with the pure-arm candidates. There is no need to list every latent label or sort an enormous collection of outputs.

There is a stronger early readout. Let the current primal and dual be exact optima for the current bank. Every positive-weight arm word is tight for its corresponding dual inequality. If their root-expanded supports share even one label, the two tight inequalities at that label cancel the feature price. The actual pair therefore attains the LP lower bound and solves the mixed problem already. It is unnecessary to wait for equality of the complete distributions. Unless this test succeeds, the two supports are disjoint. If their union has size \(s\), then
\[
                    \|\delta\|_1=2,
                    \qquad \|\delta\|_2\ge2/\sqrt s.
\]
This is a quantitative discrepancy of the current optimal pair. It is not a lower bound on the increase of the physical LP objective when the next test is added.

## 11. Why a shared scalar lift does not remove the negative-price tracks

The following obstruction concerns one ordinary scalar auxiliary lift, not an arbitrary coupled \(E\)-lattice gadget. Suppose several positive quadratic terms share the same integer variable \(v\equiv at\pmod M\). Completing the square gives
\[
 \min_{v\equiv at\ (M)}\sum_j\alpha_j(v+c_j)^2
                  =w g_M(at+b)+C,
 \qquad w=\sum_j\alpha_j>0,
 \tag{18}
\]
with an arbitrary rational center \(b\). For even \(M\ge4\), (18) cannot equal \(-g_M(t)\) on every integer label.

First, \(a\) must be a unit modulo \(M\): otherwise the right side has a smaller period, whereas \(-g_M\) has a unique maximum in one period. Its equality at \(t=1,-1\) forces \(2b=0\pmod M\). Indeed equal circle distances imply that the two arguments are equal or opposite modulo \(M\); the first case would give \(2a=0\pmod M\), impossible for a unit when \(M\ge4\). The choice \(b=0\) has a minimum at \(t=0\), so \(b=M/2\). Comparing the extrema forces \(w=1\) and \(C=-M^2/4\). Equality at \(t=1\) would now require an integer square equal to \((M/2)^2-1\), which lies strictly between consecutive squares for \(M/2\ge2\).

Thus the centered and half-shifted positive terms cannot be combined simply by requiring them to use one common lift. Their separate nearest representatives matter. This does not exclude another joint representation with coupled auxiliary coordinates or a different arithmetic operation.

## 12. Audit outcome and unsuccessful work

The complete feature family has no exponent-two integrality gap. Explicit sparse separation, compact binary-flat separation, general-modulus sparse separation, and the signed-price identity have direct proofs above. The binary statement and all separator/identity calculations were independently checked.

We found no verified theorem bounding the optimal active bank, the number of adaptive iterations, or the resulting affine pricing ranks on every marked input. We also found no verified physical example forcing an exponentially large *optimal* dual support; the feature-space dimension alone does not establish that claim. Earlier counterexamples for partial odd-prime character banks do not contradict the complete-family result and were not reused as evidence here.

No fresh nonprincipal inputs were tested in this cycle. The experimental count is zero, and no empirical success rate is asserted. The missing unrestricted step is to bound or bypass the physical pricing and iteration costs using the given Gram and marking, while retaining a minimum. The published release is unchanged.
