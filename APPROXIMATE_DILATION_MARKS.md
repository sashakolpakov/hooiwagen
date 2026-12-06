# Native marks from approximate multiplicative Fourier structure

Let \(p\) be prime, \(N=p-1\), \(\zeta=\exp(2\pi i/p)\), and \(g:\mathbb F_p\to\mathbb Z\) a signed physical histogram with \(|g(r)|\le H\), \(H\ge1\). Assume that its augmentation and every prescribed additive Fourier evaluation \(\sum_r g(r)\zeta^{vr}\) are priced to certified absolute precision. For two independent graded children with a shared additive label, evaluations of the mismatch histogram are products of the children's evaluations at opposite frequencies, summed over compatible written grades. Include the cost of producing the signed child evaluations, grade choices and working precision. [Aggregate native mark readout](AGGREGATE_NATIVE_MARK_READOUT.md)

Suppose that after excluding at most \(s\) foreign sites there is a function \(V\) on \(\mathbb F_p^\times\) with a constant and at most \(k\) other multiplicative Fourier modes such that \(\sum_{\rm good}|g-V|^2\le E\). The modes may have arbitrary order and complex coefficients. Their indices, amplitudes, the excluded sites and the constant are all unknown. For accuracy \(0<\tau\le H+1\), the procedure estimates \(g(0)\) to absolute error \(\tau\) with failure probability at most \(\delta\). It uses polynomially many operations and prescribed evaluations in
\[
  1+k+s+E/\tau^2+\log(pH)+\log^+(1/\tau)+\log(1/\delta).
\]
In particular \(\tau=1/4\) gives an exact integer. An input bound on \(E/\tau^2\) suffices. The hypothesis is absolute squared error in the foreign counts. An unnormalized multiplicative circulant built from those counts has squared Frobenius error \(N\) times the corresponding squared error of its generating row.

## Suppressing unnamed modes

When \(N\le 2s(k+1)\), use full additive Fourier inversion. Otherwise choose the least-squares fit in the promised space on the good sites. Its error is at most \(\min(E,NH^2)\), since the zero function is available. Fourier orthogonality gives
\[
   \|V\|_\infty^2\le (k+1)\|V\|_2^2/N .
\]
The good sites therefore contain at least half its squared norm. The triangle inequality there gives \(\|V\|_2\le 2\sqrt{2N}H\). In the decomposition \(g=V+e+d\) on the foreign sites take \(e\) supported on the excluded sites and \(d\) supported on their complement. Thus \(\|e\|_1\le U=sH(1+3\sqrt{k+1})\) and \(\|d\|_2^2\le E\).

Let \(T_a g(r)=g(ar)\), \(D=32(k+1)\). Find \(a\in\mathbb F_p^\times\) satisfying \(a^{N/\ell}\ne1\) for each prime \(\ell\le D\) dividing \(N\). Sieving integers through \(D\) suffices. A uniform unit passes with probability \(\prod_{\ell}(1-1/\ell)\ge1/D\), by comparison with the telescoping product over all integers from 2 to \(D\). Cap the number of trials for the allocated error budget. Apply the positive averaging polynomial
\[
  J(T_a)=\prod_{j=2}^{D}(1+T_a+\cdots+T_a^{j-1})/j .
\]
For every character of order \(2\le j\le D\), its value at \(a\) has exact order \(j\). Indeed the discrete logarithm of \(a\) against an abstract generator is coprime to every prime dividing \(j\). Hence \(J\) removes that character. Its degree is \(D(D-1)/2\); its coefficients have a common denominator \(D!\).

Independently draw a uniform unit \(b\) and apply \(((1+T_b)/2)^m\). For a character of order \(j>D\), the argument of its value at \(b\), in turns, is a uniform multiple of \(1/j\). The probability of distance less than \(1/[64(k+1)]\) from an integer is at most \(2/[64(k+1)]+1/j\). With probability at least \(15/16\), every surviving nonconstant mode avoids this interval. For such a mode the binomial average has multiplier of absolute value at most \(\exp(-2m/[64(k+1)]^2)\), by the cosine bound. Take \(m=O((k+1)^2\log(2+pH/\min(1,\tau)))\) with a sufficiently large absolute constant. Orthogonality and the preceding bound on \(\|V\|_2\) make the remaining nonconstant part have norm at most \(\tau/100\).

Both averages fix the origin and constants, contract the two-norm and the one-norm, and commute. Their product uses at most \(J_*=(1+D(D-1)/2)(m+1)\) scaled copies of the original histogram. It increases the support of \(e\) to at most \(s'=sJ_*\), retaining \(\|e'\|_1\le U\). On the successful event the averaged foreign profile is an unknown constant plus \(e'\) and a diffuse term of squared norm at most \(E'=(\sqrt E+\tau/100)^2\). Computing any additive Fourier reading of this averaged histogram requires at most \(J_*\) input readings, at known rescaled frequencies. No successful value of \(b\) has to be recognized.

## Cancelling an arbitrary foreign constant

The following estimator allows the constant to differ substantially from the foreign mean when one exceptional site has very large mass. Choose integers
\[
  T\ge C(1+s'+E'/\tau^2),\qquad
  m_0=\max(1,\lceil\log_4(100(U+1)/\min(1,\tau))\rceil),\qquad
  L=m_0(T-1)+1 ,
\]
taking \(T\) the least such integer for a sufficiently large absolute constant \(C\). If \(p\le C L^2\), use full additive inversion of the original histogram. In the remaining case put
\[
 P(x)=\left|T^{-1}\sum_{j=0}^{T-1}\zeta^{jx}\right|^{2m_0}.
\]
Its nonnegative Fourier weights, in the convention \(P(x)=\sum_t w_t\zeta^{tx}\), sum to one and are supported on \([-(L-1),L-1]\). The zeroth weight \(c_0\ge1/L\) is the sum of squares of the coefficients of the polynomial \((T^{-1}\sum_{j<T}X^j)^{m_0}\), whose \(L\) coefficients sum to one.

Choose a uniform nonzero \(v\) and uniform \(u\) outside \(v[-(L-1),L-1]\), and set
\[
   a_0=(p c_0)^{-1},\qquad
   K(r)=P(vr)\,[a_0+(1-a_0)\zeta^{ur}].
\]
Here \(0<a_0<1\), \(K(0)=1\), and \(\sum_{r\in\mathbb F_p}K(r)=1\) exactly. Hence every constant on the foreign sites has zero contribution. The estimator is the real part of the sum of the averaged histogram against \(K\). It uses at most \(4L\) readings, including the known augmentation, with nonnegative real weights summing to one.

At an exceptional site the probability that \(\|vr/p\|_{\mathbb R/\mathbb Z}<1/T\) is at most \(3/T\). Except with probability \(3s'/T\), the geometric-sum bound gives \(P(vr)\le4^{-m_0}\) on all exceptional sites, and their total contribution is at most \(\tau/100\). For the diffuse term \(d'\), a uniform unrestricted \(u\) gives, conditional on \(v\), mean squared modulated contribution \(\sum_r|d'(r)|^2P(vr)^2\). Restricting \(u\) to the allowed set costs a factor of at most two. Parseval on the original length-\(T\) sum and \(P^2\le|T^{-1}\sum_{j<T}\zeta^{jx}|^2\) give \(\mathbb E_v P(vr)^2\le 2/T\) for \(r\ne0\). Thus the modulated diffuse term has mean square at most \(4E'/T\). The unmodulated correction is bounded deterministically by
\[
  a_0\|d'\|_2\sqrt{\sum_r P(vr)^2}
       \le L\sqrt{E'/(pT)}.
\]
These bounds and Markov's inequality give total error below \(\tau\) with probability greater than \(3/4\) for sufficiently large \(C\), including the possible failure of the binomial averaging step and an additive evaluation error at most \(\tau/100\). Repeat with independent choices and take a median. Sampling from the restricted offset set can use rejection with a cap and an allocated error budget. The kernel weights are rational with polynomial bit lengths by ordinary polynomial multiplication. All estimates use convex combinations of input readings. Charge the evaluation oracle's intermediate absolute-weight guards even when its final value is small. [Related centered-mean prefix filter](PIVOT_FOURIER_PREFIX_COUNTS.md)

## Arbitrary real low-rank approximants to the whole dilation matrix

Here an entrywise hypothesis on the full matrix implies the preceding row hypothesis with zero diffuse error. Form \(A_{h,x}=g(hx)\) on the \(N\) multiplicative labels. Suppose *some* real rank-\(k\) matrix has entries within \(\xi\) of \(A\) except in at most \(SN\) cells in total. Take \(k\ge1\) as an upper bound and
\[
  \xi<[(k+1)^2(2(k+1)(H+1))^{k+1}]^{-1}.
\]
Then there is a rational-valued vector whose translates span dimension at most \(k\) and which agrees with \(g\) except at at most \((Ck)^{O(k)}(S+1)\) sites for an absolute constant \(C\). The approximating matrix need not be a dilation matrix. Its factors and its exceptional cells need not be supplied.

Put \(B_0=\lceil 2(k+1)S\rceil+1\). All but at most \(N/[2(k+1)]\) rows have at most \(B_0\) exceptional entries. Measure distances of functions by the number of unequal entries. Starting with the zero rational span, at dimension \(j\) use thresholds
\[
      T_j=(4k+4)^{k+1-j}(k+1)B_0,\quad 0\le j\le k+1 .
\]
The span of the selected translates has minimum nonzero support greater than \(T_j\), with infinite distance for the zero span. If any translate of \(g\) is farther than \(T_{j+1}\) from this span, append it. Linear combination with a nonzero scalar preserves the new minimum-distance bound. This argument constructs an existence certificate only; the algorithm below uses the derived budget.

There cannot be \(k+1\) appends. A single simultaneous multiplicative translation puts all \(k+1\) selected rows among the good rows, by the union bound. Delete the union of their at most \((k+1)B_0\) exceptional columns. The remaining rows are still independent, since a common translation preserves minimum support. There is a nonzero integer \((k+1)\)-minor. A dependence among rational rows over the reals would also give a rational dependence. The corresponding real approximant minor vanishes. Expanding both determinants and telescoping each product bounds their absolute difference by \((k+1)!(k+1)(H+1)^k\xi<1\), a contradiction.

At the stopping stage \(V_0\) is a span of \(j\le k\) actual rational translates, its minimum support exceeds \((4k+4)L\), and every translate is within \(L=T_{j+1}\) of \(V_0\). For each \(h\) send each basis vector to the unique member of \(V_0\) within \(L\) of its \(h\)-translate. Call the linear extension \(\rho(h)\). Outside at most \(kL\) sites the equality \((\rho(h)v)(x)=v(hx)\) holds simultaneously for every \(v\in V_0\). Thus \(\rho(h)\rho(t)v\) and \(\rho(ht)v\) differ on at most \(3kL\) sites; the distance bound makes them identical. The identity element acts identically, so these maps are an invertible rational representation.

For the evaluation functional \(\phi_x\) on \(V_0\), put \(\psi_x=\phi_x\rho(x)^{-1}\). For uniform independent \(x,h\), \(\psi_x=\psi_{hx}\) with probability at least \(1-kL/N\). The pair \((x,hx)\) is uniform independent. Its collision probability is bounded above by the largest atom of the distribution of \(\psi_x\). Choose a most frequent functional \(\psi\), and take \(v_0\in V_0\) within \(L\) of \(g\). Then \(x\mapsto\psi\rho(x)v_0\) differs from \(g\) on at most \((k+1)L\) sites. Its translation span has rational dimension at most \(k\). When this bound reaches \(N\), scanning \(p\) costs only the advertised exceptional-site budget. Finite cyclic shift is diagonalizable over the complex numbers, so the resulting function has at most \(k\) multiplicative modes. The procedure of the first two sections now applies with \(s=(k+1)T_0,E=0\), without constructing any part of \(V_0\). This yields quasipolynomial time when \(k\) is polylogarithmic and \(S+1\) is quasipolynomial, subject to the stated physical Fourier prices and bit bounds.

### Checking the recovered structure

In this rigidity case one can test an exact sufficient condition before accepting an integer answer. Each character order \(j\) in the rational representation has \(\varphi(j)\le k\), since its primitive root eigenvalue has that rational degree. Also \(\varphi(j)^2/j=\prod_{\ell^a\parallel j}\ell^{a-2}(\ell-1)^2\ge1/2\), the only factor possibly below one coming from \(\ell=2,a=1\). Use the first polynomial \(J\) with \(D=2k^2+2\) and the corresponding certified multiplier. The integer histogram \(u=D!\,J(T_a)g\) is bounded by \(H'=D!H\) and is constant outside the origin and at most \((1+\deg J)s\) foreign sites. Put \(w=1+(1+\deg J)s\). Use direct inversion when \(p\le 16(w+1)^2\).

For larger \(p\), write \(u=B+z\) on the whole prime circle, with \(z\) an integer vector of support at most \(w\) and \(\|z\|_\infty\le2H'\) on a correct instance. At nonzero additive frequencies the transforms of \(u,z\) agree. Here is an explicit sparse readout using real-root isolation. Choose a uniform shift \(b\). With probability at least \(1-w^2/p\), the numbers \(x_r=2\cos(2\pi(r+b)/p)\) are distinct on the hidden support; a collision between two sites forbids one \(b\). Set \(\ell=2w+2\). Compute the real moments
\[
   \sum_r z(r)\cos(2\pi\ell(r+b)/p)\,x_r^j,\qquad 0\le j\le2w.
\]
Expanding the powers uses additive frequencies in \(\pm\ell+[-2w,2w]\), all nonzero. The real weights have absolute value at least \(1/(2p)\) when \(z(r)\ne0\), since \(p\) is odd. Distinct nodes have distance at least \(c/p^2\) by the cosine difference identity and the minimum nonzero sine at integer multiples of \(\pi/p\), for an absolute \(c>0\).

At the true support size \(v\), the leading \(v\)-square Hankel determinant is a product of the weights and a squared Vandermonde. Its absolute value is at least \((2p)^{-v}(c/p^2)^{v(v-1)}\); every larger determinant vanishes. Use the largest size clearing half a uniform lower bound for nonzero true-size determinants, allowing \(v=0\). Solve the leading system for the monic node polynomial. Cramer's rule, the separation bound and moment magnitudes at most \(2wH'2^{2w}\) allow coefficient error \(p^{-O(w)}2^{-O(w)}\) using \(\operatorname{poly}(w,\log p,\log H')\) bits. Choose the constants so that the approximation has opposite signs at the endpoints of the radius \(c/(8p^2)\) interval around each true simple root; the true monic polynomial has absolute value at least \((c/(8p^2))^v\) there. A rational approximation of its coefficients meets this test by the triangle inequality on \([-3,3]\). Isolate those real roots by Sturm bisection, subdividing only occupied intervals; rational split points that are roots can be emitted directly. The degree and required resolution give polynomial bit cost. Each interval yields the pair of possible residues \(r,-2b-r\) by monotone inversion of cosine on the half-circle (or binary search over the half-circle grid). The separation and requested precision permit unique identification of the grid ordinate. On their union, at most \(2w\) sites, solve a complex Vandermonde system using positive consecutive additive frequencies; separation of roots of unity is at least \(c'/p\), giving polynomial-bit accuracy for rounding the weights to integers. Remove zero weights and apply the stated support and height checks.

Verify the proposed sparse \(z\) at fresh independent uniform nonzero frequencies. If its difference with \(u\) is not constant, the tested discrepancies are the conjugates of a nonzero algebraic integer, all bounded in magnitude by \(J_0=pH'+2wH'+1\). Their product has absolute value at least one. At least half therefore have magnitude above \(1/(2J_0)\). Repetition at error below \(1/(16J_0)\) certifies the identity up to the allocated false-acceptance probability. Compute \(B=(\sum_r u(r)-\sum_r z(r))/p\) and return \((B+z(0))/D!\), checking integrality. Unpromised inputs may fail the test. This validation of the exact sparse case uses only supplied transfer evaluations and can also terminate successfully whenever it finds such a representation for another reason. Mere diffuse-error estimates in the first two sections have no such exact sparse-identity certificate.

## A two-child initial state

Let the native part of a written physical grade contain \(M>0\) distinct words, with an injective binary encoding in two child blocks. Choose independent quadratic and Walsh sign seeds on the two blocks, as in the signed-shell construction. The resulting signed native count \(F=g(0)\) satisfies \(\mathbb E F^2=M\), \(\mathbb E F^4\le9M^2\), and \(\mathbb E|F|\ge\sqrt M/3\). To use the estimator, price the additive Fourier transform of the *signed mismatch* by the two child transforms. Local quadratic seeds or their compressed evaluations have to be included in those costs. [Independent child marks](SHORT_SIGNED_WINDOW_STATE.md#independent-marks-on-the-two-children)

Assume that outside a fraction \(\beta_0\) of sign/frequency choices the foreign profiles have the preceding structure with \(E\le R M\). Choose uniform budgets \(k,s,R,H\) and \(0<\epsilon<1\). The estimator can use \(E'/\tau^2\le(\sqrt R/\epsilon+1/100)^2\) with the analysis scale \(\tau=\epsilon\sqrt M\). Use \(\epsilon\) for precision and for the logarithmic suppression parameters, since \(M\ge1\). No step needs the actual \(M\). If \(\tau>H+1\), an estimator accurate at scale \(H+1\) is unnecessary; the following error argument only needs the stated scale and the same parameter inequalities continue to hold. Let \(\beta=\beta_0+\delta\), where the median failure probability on a good mark is at most \(\delta\). Compute the approximate sign on a superposition of Walsh frequencies, uncompute its workspace, and apply the inverse Walsh transform. Original physical verification determines whether the output belongs to the desired grade and lattice.

On a successful mark a wrong sign implies \(|F|\le\epsilon\sqrt M\). The bad marks cost \(\mathbb E[|F|1_{\rm bad}]\le\sqrt{\beta M}\). The mean overlap with the signed uniform physical state is at least \(1/3-2\epsilon-2\sqrt\beta\). On averaging over seeds, the probability of observing a genuine word is at least the square of the positive part of that bound, by projection and Jensen. Classical trial coins can be fixed throughout a coherent frequency computation and sampled anew on the next preparation. The model and its modes can vary with the mark. A fully priced grade schedule and one-record-per-word encoding are needed to apply this to an unknown optimum. Establishing the foreign profile bound on arbitrary dense native inputs remains open.
