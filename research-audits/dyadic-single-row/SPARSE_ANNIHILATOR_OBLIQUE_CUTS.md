# The cost of a small-index oblique conductor cut

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) with \(n\) dyadic, \(K=R\otimes\mathbb Q\), \(\eta=\zeta_{2n}^2\), \(E=\mathbb Q(\eta)\), \(S=\mathbb Z[\eta]\), and \(m=n/2\). Use the Euclidean coefficient metric, with basis \(e_i=\zeta_{2n}^i\), \(0\le i<n\). On polynomial-bit unary split-prime ideals \(P\) constructed below, every \(E\)-linear split with bounded physical mean square distortion has a gluing index at least \(p^{\Omega(1)}\). The native even and odd coordinates attain index \(p\) and are orthogonal. The lower bound includes oblique splits chosen using the full ideal and Gram. In particular, choosing a module pseudobasis can set the index to one only at a cost in the geometry of its projections.

## A short annihilator measured in the original metric

Let \(p\equiv1\bmod 2n\) be prime, \(\omega\) have order \(2n\) modulo \(p\), and
\[
 P=(p,\zeta_{2n}-\omega),\qquad
 \mu=\min_{0\ne x\in P}\|x\|^2 .
\]
For \(p\le2^n\) set \(\delta=n/(4\log_2p)\). Every \(z\in P^\#\setminus R\) has \(\|z\|^2\ge\delta\). Indeed \(P^\#/R\) has prime order \(p\) and is stable under \(R\). The scalar orbit of the class of \(z\) thus has order \(p\), which is the norm of its denominator ideal. Apply the denominator-energy inequality. [Denominator theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

Let \(N\subseteq P\) be any full-rank \(S\)-submodule of index \(H\), and let \(T:K\to K\) be rational linear with \(T(N)\subseteq P\). A field multiplier means a map \(x\mapsto bx\) for a single \(b\in K\). For any \(1\le k\le m\) with \(2^k\binom mk>2H\), every \(T\) which is not a field multiplier satisfies
\[
 \|T\|_{\rm op} \ \ge\ \frac{\min(\sqrt\delta,\sqrt\mu/2)}{2k}.
                                                                    \tag{1}
\]
For an \(E\)-linear \(T\) one also has
\[
 \frac{\|T\|_{\rm HS}^2}{n} \ \ge\
                \frac{\min(\delta,\mu/4)}{16k}.                      \tag{2}
\]
The Hilbert–Schmidt norm and operator norm are in the physical coefficient metric.

To see the rigidity behind both inequalities, let \(A\) be a rational map with \(A(P)\subseteq P\). If every \(A^*e_i\) has length strictly below \(\sqrt\delta\), then \(A^*e_i\in P^\#\) belongs to \(R\). Consequently the matrix of \(A\) is integral. Its induced additive endomorphism on \(R/P=\mathbb F_p\) is multiplication by a scalar. Thus \(Ae_i-\zeta_{2n}^iAe_0\in P\) for all \(i\). If every \(Ae_i\) has length strictly below \(\sqrt\mu/2\), all these differences vanish, proving \(A=M_{Ae_0}\), where \(M_b\) denotes field multiplication by \(b\).

The ideal \(\mathfrak a=\{s\in S:sP\subseteq N\}\) has norm at most \(H\). Locally in the finite \(S\)-module \(P/N\) the exponent of the annihilator is the largest elementary-divisor length and the module length is their sum. Form the \(2^k\binom mk\) signed sums \(s=\sum_{i\in U}\pm\eta^i\) with \(|U|=k\) and \(U\subseteq\{0,\ldots,m-1\}\). They are distinct since the powers form an integral basis of \(S\). Two sums in the same residue class modulo \(\mathfrak a\) have a nonzero difference \(h\) with \(hP\subseteq N\) and \(\|M_h\|_{\rm op}\le2k\). Then \(A=T M_h\) preserves \(P\). If the strict reverse of (1) held, all columns of \(A,A^*\) would satisfy the preceding rigidity test. Since \(h\ne0\), \(A\) being a field multiplier would force \(T\) to be one too.

For (2), choose a uniformly random signed sum on those subsets. Each \(M_{\eta^i}\) is orthogonal. Averaging over the signs kills the cross terms and gives
\[
              \mathbb E\|T M_s\|_{\rm HS}^2=k\|T\|_{\rm HS}^2 .
\]
At least half the sums satisfy \(\|T M_s\|_{\rm HS}\le\sqrt{2k}\|T\|_{\rm HS}\). Two of these good sums coincide modulo \(\mathfrak a\), giving \(h\ne0\) and \(\|A\|_{\rm HS}\le2\sqrt{2k}\|T\|_{\rm HS}\). Both \(A\) and \(A^*\) commute with the orthogonal \(M_\eta\). Each therefore has two orbits of columns of constant length, each of size \(n/2\). Every column length of either map is at most \(\sqrt{2/n}\|A\|_{\rm HS}\le4\sqrt{k/n}\|T\|_{\rm HS}\). The rigidity test proves (2). If \(T,N\) are supplied, integer normal form applied to the conditions \(sP\subseteq N\) computes \(\mathfrak a\). On the least passing \(k\), enumeration tests at most \(O(mH)\) sums since the ratio of successive counts is at most \(2m\). Squared Hilbert–Schmidt tests and residue collisions are exact. This cost is only for acquiring \(h\) on a named cut.

## The source family and the matching scale

Take sufficiently large dyadic \(n\), \(L=\log_2 n\), \(t=\sqrt{n/L}\), and \(X=2^{\lceil\sqrt{nL}\rceil}\). There are \(\gg X/(n\log X)\) split primes \(p\in[X,2X)\) by Siegel–Walfisz with modulus \(2n\le(\log X)^3\). Apart from a fraction \(2^{-\Omega(\sqrt{nL})}\) of those primes, **every** primitive site above them has
\[
         \mu=\Theta(t),\qquad \delta=\Theta(t).                     \tag{3}
\]
For the lower bound take \(b=\lfloor t/4\rfloor\). A coefficient word through squared grade \(b\) has integer \(\ell_1\)-norm at most \(b\), so there are at most \((2n+1)^b\) such words, by signed unit positions and zero padding. For a nonzero one, AM–GM and Parseval give \(1\le |N_K(x)|\le b^{n/2}\). Every prime at which \(x\) vanishes at any native site divides this one integer. There are at most \(n\log_2 b/(2\log_2 X)\) such primes in the interval per word. The resulting union bound is \(2^{(1/4+o(1))\sqrt{nL}}\) bad primes. For the upper bound choose \(j=\lceil3t\rceil\). The \(\binom nj\ge(n/j)^j>2X\) binary \(j\)-subsets have two distinct representatives with the same value modulo \(P\), giving a nonzero difference of squared norm at most \(2j\). The formula for \(\delta\) gives its order directly. The ideals, their ordinary Hermite bases, and the transported marks have polynomial bit descriptions. Uniform progression sampling and primality testing find a split prime in expected polynomial time. To find \(\omega\), raise a uniformly random nonzero field element to \((p-1)/(2n)\) and repeat until \(\omega^n=-1\), which succeeds with probability \(1/2\). This construction samples the high-minimum property with the stated probability. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html) · [Earlier norm-divisor sieve at a different prime scale](../../PROFILE_REALIZABILITY.md)

Let \(K=U\oplus V\) be any pair of \(E\)-lines, \(T\) the projection onto \(U\) along \(V\), and \(N=(P\cap U)\oplus(P\cap V)\). Then \(T\) is \(E\)-linear, \(T(N)\subseteq P\), and \(H=[P:N]\) is its gluing index. A proper projector is never a field multiplier. If \(H\le2^{C L^2}\), an integer \(k=O_C(L)\) satisfies the signed-count test. Equations (2) and (3) give
\[
        \|T\|_{\rm HS}^2/n=\Omega_C\!\left(\sqrt n/L^{3/2}\right).
                                                                    \tag{4}
\]
At \(H=1\) one may use \(k=1\). Conversely, if \(\|T\|_{\rm HS}^2/n\le A\) for a fixed \(A\), take \(k=\lfloor c_A t\rfloor\) with \(c_A>0\) small enough that (2) would exceed \(A\). Thus \(2H\ge2^k\binom mk\), which implies \(\log_2H=\Omega_A(tL)=\Omega_A(\log p)\). The native split \(U=E,\ V=\zeta_{2n}E\) has \(\|T\|_{\rm HS}^2/n=1/2\). Each pure coordinate is cut by the degree-one prime \((p,\eta-\omega^2)\) of \(S\), giving \([P:(P\cap U)\oplus(P\cap V)]=p\).

Equation (1) also applies without any \(E\)-linearity of \(T\). On these inputs, an ordinary isometry of a quasipolynomial-index native \(S\)-stable core \(N\) into \(P\) must be a field multiplier on its rational span. In particular an alternative isometric mark satisfying \(T^m=-1\) must multiply by \(\zeta_{2n}^{2j}\) with \(j\) odd and generates the very same half-conductor field. For the original \(P\) the whole ordinary automorphism group consists of its \(2n\) signed rotations. For example, (1) forces every automorphism to be field multiplication, and a multiplier preserving \(P\) and its coefficient metric is an algebraic unit all of whose conjugates have modulus one.

Every oblique projector orthogonal for a comparison metric whose physical norm distortion is bounded has bounded physical operator norm, hence bounded normalized Hilbert–Schmidt norm. Therefore allowing such comparison metrics, or changing to an integral projective \(S\)-pseudobasis, cannot simultaneously ensure a quasipolynomial gluing index and bounded distortion on this family. Earlier native results include the exact minimum orthogonal gluing index and a near-isometry index bound. The signed annihilator allows arbitrary oblique projectors and prices their average square distortion. The restriction on foreign marks requires the core to be stable under the native \(S\)-action. The argument gives no lower bound for an implicit common-label optimizer or a method which predicts the one winning target from the full input. [Exact orthogonal index](../../ORTHOGONAL_CONDUCTOR_INDEX.md) · [Earlier near-isometry criterion](../../BLIND_SMALL_GLUE_FRAMES.md#a-near-isometry-index-bound-for-every-native-input-in-the-hard-interval) · [Oblique-fiber algorithm](FROBENIUS_INVOLUTION_CARRY_SEARCH.md)
