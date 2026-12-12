# Hidden single-filter SVP from a conjugate ratio and sum

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathcal O_K\), and \(\tau(\zeta)=-\zeta\). Draw the coefficients of \(f\in R\) independently from a fixed centered, nonconstant, bounded integer law of variance \(v\). Give a free rank-one module the squared norm \(c\|fx\|_{\rm coeff}^2\) in a hidden coefficient basis, with any common positive rational scale \(c\). The input is its Gram and the integral matrix for \(\zeta\) in the same arbitrary lattice basis. The law includes fair signs and centered ternary coefficients.

**Theorem.** On a fraction \(1-o(1)\) of inputs, a zero-output-error quantum algorithm returns the entire physical shortest shell and witnesses for all successive minima in expected \(\exp(O(\log^2(2n)))\operatorname{poly}(\beta)\) time, where \(\beta\) is the written input length. One rank-128 canonical filtration and a constant number of rank-one list-decoding calls suffice per successful pass. A deterministic coefficient enumeration finishes the search. The expectation is over the algorithm on each good input. The fraction statement allows the singular event \(f=0\), which has exponentially small probability. The proof needs neither a supplied generator nor a congruence class for \(f\bar f\) itself. [Hidden fractional-ideal coordinates](UNEQUAL_FILTER_HIDDEN_SVP.md#exact-shell-and-verification) · [Known-chart enumeration](RANDOM_INTEGER_FILTER_SVP.md#from-small-balls-to-exact-enumeration)

## The public affine ideal of the ratio

From the marking and bilinear form obtain fractional-ideal coordinates \((J,\alpha)\) with \(q(x)=\operatorname{av}(\alpha x\bar x)\), where \(\operatorname{av}\) averages over the \(n\) embeddings of \(K\). Scalar rotation identifies a rational cyclic basis, and the trace pairing gives \(\alpha\) by linear algebra. In the hidden chart \(J=v_0R\), \(h=\alpha v_0\bar v_0=c f\bar f>0\), and the computed fractional ideal of Hermitian pairings is \(V=\alpha J\bar J=hR\). Write
\[
       y=h/\tau h,\qquad A=V/(\tau V)=yR,\qquad N(A)=1 .
\]
The ideal quotient here and below means multiplication by the inverse fractional ideal. It is computed from the input.

Write \(\mathfrak p=(\pi)=(1-\zeta)\) for the only prime over 2, and normalize \(v_{\mathfrak p}(\pi)=1\). For all \(u\in R_{\mathfrak p}\), \(\tau u\equiv u\bmod 2R_{\mathfrak p}\). This holds coefficientwise on \(R\), and extends by inverting the odd local denominators. For \(m=v_{\mathfrak p}(V)\), \(h/\pi^m\) is a local unit, so
\[
              y\equiv (\pi/\tau\pi)^m\pmod{2R_{\mathfrak p}} .
\]
The ratio \(\pi/\tau\pi\) is a global unit, congruent to one modulo \(\mathfrak p^{\,n-1}\) because \(\pi-\tau\pi=-2\zeta\). Its square is one modulo \(2R\). In the present case \(h\in K^+\), so \(m\) is even by total ramification of \(\mathfrak p\) in \(K/K^+\). Thus the local residue of \(y\) is always **one**, even for a fractional original value ideal and an unknown rational metric scale.

Since \(A_{\mathfrak p}=R_{\mathfrak p}\), clear the denominators of \(A\) by an odd positive integer \(D\). The integral ideal \(DA\) is coprime to \(2R\). By integer normal form or ideal CRT choose \(s\in DA\) with \(s\equiv D\bmod 2R\), and put \(r=s/D\). Then \(r\in A\) and
\[
                         y\in r+2A .
\]
Indeed the containment holds at \(\mathfrak p\) by construction. At all other primes 2 is a unit and \(y,r\in A\). This calculation works with ordinary fractional-ideal bases; it uses no global generator.

## An explicit polynomial recovering the hidden ratio

For any fixed \(d\ge2\), consider the \(R\)-module
\[
   M=\bigoplus_{j=0}^{d-1}(2A)^{-j}(T-r)^j\ \subset K[T]_{<d}.
\]
Every one of these polynomials takes an integral value at \(y\). Define \(C_j\) to be the usual first-kind Chebyshev polynomial, \(C_j(\cos t)=\cos(jt)\). Give \(M\) the rational coefficient metric that makes the following polynomials orthonormal at every embedding, with the usual normalized coefficient norm on \(K\):
\[
        Q_j(T)=(1+T)^{d-1} C_j\!\left(\frac{2T}{1+T}-1\right),
              \qquad 0\le j<d.
\]
Each \(Q_j\) is an integer polynomial. The map \(P(U)\mapsto(1+T)^{d-1}P(T/(1+T))\) sends \(U^j\) to \(T^j(1+T)^{d-1-j}\), a monomial-coordinate change of determinant one. The leading coefficient of \(C_j(2U-1)\) is \(2^{2j-1}\) for \(j\ge1\), and \(C_0=1\). Hence the coefficient determinant of the \(Q_j\) has absolute value \(2^{(d-1)^2}\). Translation by \(r\) on the module side is also triangular of determinant one, regardless of the sizes of the embeddings of \(r\). In length units the normalized determinant is therefore
\[
      \operatorname{nd}(M)
       =2^{-(d-1)/2}\,2^{-(d-1)^2/d}.
\]
The first factor uses \(N(A)=1\) and the average of the exponents \(0,-1,\ldots,-(d-1)\).

For \(t>0\), \(|C_j(2t/(1+t)-1)|\le1\). Thus the local evaluation operator norm at \(t\) is at most \(\sqrt d(1+t)^{d-1}\). In particular, if
\[
     \sqrt d\left(
        \frac{\operatorname{GM}(1+h/\tau h)}
             {2^{\,3/2-1/d}}\right)^{d-1}<1,                    \tag{1}
\]
the first nonzero canonical filtration term of \(M\) vanishes on \(y\). To see this, if evaluation on that semistable term were nonzero, divide by its saturated kernel. The quotient has field rank one and normalized determinant at most that of the term, hence at most \(\operatorname{nd}(M)\). The normalized determinant of its image is at most this times the geometric mean of the local evaluation norms. The image is a nonzero integral ideal of \(R\), with normalized determinant at least one. This contradicts (1). Exact filtration and factoring any nonzero polynomial of that term over \(K\) therefore yields \(y\) among at most \(d-1\) linear roots. Check reality, total positivity, \(y\tau y=1\), \(yR=A\), and \(y-r\in2A\). Any fixed upper bound below \(2\sqrt2\) on \(\operatorname{GM}(1+y)\) suffices at some fixed \(d\). [Canonical filtration evaluation and underlying algorithm](TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

There is also a logarithmic-energy explanation for the use of the coset \(r+2A\). If \(E_1,E_2\) are independent mean-one exponentials, \(Y=E_1/E_2=U/(1-U)\) in distribution, with \(U\) uniform on \([0,1]\). For independent copies,
\[
 \mathbb E\log|Y-Y'|
 =\mathbb E\log|U-U'|-2\mathbb E\log(1-U)=-\tfrac32+2=\tfrac12<\log2.
\]
The geometric mean of \(Y\) is one. Its arithmetic mean is infinite. Criterion (1) only uses \(\operatorname{av}\log(1+y)\), which permits this law without a first-moment assumption. For this particular law a separate rational quadrature certificate reduces the first ring rank to 18. [Rank-18 reciprocal interpolation certificate](RECIPROCAL_RATIO_STENCIL.md)

## From a ratio to the actual generator

For each retained \(y\), form \(W=(1+1/y)V\). On the true branch
\[
                     W=zR,\qquad z=h+\tau h,\qquad
                     h=z/(1+1/y).
\]
This is the **exact principal ideal of the sum**. Directly adding \(V\) and \(\tau V\) could yield a larger ideal and lose determinant. Let \(g_z=N(W)^{1/n}\), computed by ideal determinant arithmetic. Every fractional ideal of \(R\) in coefficient norm is semistable because the first canonical term is preserved by the irreducible rational isometry \(\zeta\). Thus \(\operatorname{nd}_{\min}(W)=g_z\). Apply the arbitrary-center decoder with parameter \(21/20\) to \(W\) at a positive rational approximation to \(4g_z/3\) within relative \(1/n\). It returns all points through radius at least \(20g_z/21\) with constant success probability at fixed ring rank. When the true \(z\) falls in this ball, retain it by exact reality, positivity, \(\tau z=z\), and \(zR=W\) tests. [Galactic Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L412)

More generally, a promise \(\operatorname{sd}(z)\le(1-\delta)g_z\) with fixed \(\delta>0\) suffices without a supplied mean, using the uniform embedding standard deviation. Some embedding is at most \(g_z\), so \(\operatorname{av}z\in[g_z,(1+\sqrt n)g_z]\). A grid of \(O_\delta(\sqrt n)\) positive rational centers at spacing \(c_\delta g_z\), with \(c_\delta\) small, includes one whose Euclidean distance from \(z\) is below \(g_z/\gamma\) for some fixed \(\gamma>1\), by the variance identity. Alternatively the existing univariate trace theorem recovers \(z\) when \(\operatorname{av}z/g_z\) falls below its trace cutoff. [Scalar trace recovery](TRACE_BOUND_EXACT_SVP.md)

For the candidates \(h'=z/(1+1/y)\) require total positivity and \(h'R=V\). Run the prescribed-generator algorithm for \(J\) and \(h'/\alpha\), and verify \(v'R=J,\ \alpha v'\bar v'=h'\) for the generator it returns. In its rotation basis compute \(\chi=(\operatorname{Tr}H/n)(\operatorname{Tr}H^{-1}/n)\). If \(\chi\le3\lceil\log_2(2n)\rceil\), enumerate through the common primal-axis energy by exact dual-basis Fincke–Pohst. The prefix bound is \((n+1)(2n+1)^{\lfloor4\chi\rfloor}\), and the independent axes show this ball contains the whole first shell and witnesses for every successive minimum. Every accepted answer is exact on the original physical input. Repeating if no chart passes gives bounded expected trials on inputs satisfying the guarantees. A generic exact search can run concurrently for the exceptional inputs. [Lenstra–Silverberg, Theorem 1.3](https://www.math.uci.edu/~asilverb/bibliography/CMorders.pdf#page=2) · [Exact terminal enumeration](RANDOM_INTEGER_FILTER_SVP.md#from-small-balls-to-exact-enumeration)

## Probability, constants and bit cost

Let \(w_\sigma=|\sigma f|^2/(nv)\) and \(s_\sigma=w_\sigma+w_{\sigma\tau}\). For \(n\ge4\) the two frequencies in this pair are distinct and nonconjugate. At representatives of different orbits under \(\tau\) and complex conjugation, the resulting four frequencies are distinct modulo conjugation. Their centered Fourier vectors have block covariance \(I/2\) in up to eight real dimensions, by orthogonality. The summands are independent of norm \(O(n^{-1/2})\). The triangular-array central limit theorem gives, uniformly along such pairs of orbits, convergence to independent circular Gaussians. Equivalently one may apply convex-set Berry–Esseen to disks and balls, and products of two of them, with error \(O(n^{-1/2})\). The second moment method on the empirical averages now gives the exponential law for \(w_\sigma\) and the gamma shape-two, scale-one law for \(s_\sigma\). Only \(O(n)\) pairs of indices are in the same orbit. [Convex-set Berry–Esseen inequality](https://doi.org/10.1137/S0040585X97981123)

The translated small-ball bound \(\Pr(w_\sigma\le t)\ll t\) for \(n^{-2}\le t\le1\) gives \(\min w_\sigma\ge n^{-2}\) outside probability \(O(1/n)\). Integrating the clipped lower tails proves uniform integrability in probability of the negative logarithms of \(w_\sigma\) and \(s_\sigma\ge w_\sigma\). Uniform subgaussian bounds on each centered Fourier evaluation control the upper logarithms and both quadratic moments by truncation. Consequently
\[
 \begin{split}
 \operatorname{av}\log w_\sigma&\longrightarrow-\gamma_{\rm E},&
 \operatorname{av}\log s_\sigma&\longrightarrow1-\gamma_{\rm E},\\
 \operatorname{av}s_\sigma&\longrightarrow2,&
 \operatorname{av}s_\sigma^2&\longrightarrow6
 \end{split}
\]
in probability, with Euler's constant \(\gamma_{\rm E}\). Thus \(\log\operatorname{GM}(1+y)\to1\) since \(1+y=z/(\tau h)\). At \(d=128\) the logarithm of the bound in (1) tends to
\[
  \tfrac12\log128+127\bigl(1-(3/2-1/128)\log2\bigr)=-1.93079079\ldots .
\]
On the true second branch \(g_z/(cnv)\to g_*=e^{1-\gamma_{\rm E}}\). The squared distance of \(z\) from \(4g_z/3\), divided by \(g_z^2\), tends to \(2/g_*^2+(2/g_*-4/3)^2\), whose square root is \(0.92690367\ldots<20/21\). The normalized trace ratio is \(2/g_*=1.31043985\ldots\). Finally the known-chart one-filter estimate gives \(\chi/\log n\to1\) in probability. These are strict margins on a common event of probability \(1-o(1)\). [Small balls and reciprocal empirical bound](RANDOM_INTEGER_FILTER_SVP.md)

Both source algorithms take marked rational Grams. HNF/ideal arithmetic, the triangular polynomial coefficient changes, the rational norm-root approximations and the written markings have bit cost polynomial in the input for fixed \(d\). A returned filtration and its coordinates have length bounded by the source call's step budget. Factoring over \(K\), testing ideals and positivity, and performing the prescribed-generator tests take polynomial time in the written data at their stages. The first call has ring rank 128 and each second call has rank one and a fixed radius parameter. There are at most 127 candidate ratio roots and a fixed list bound per decoder call. Fixed-rank source bounds and the terminal prefix count give the stated \(\exp(O(\log^2(2n)))\operatorname{poly}(\beta)\) per good input. The implicit constant is theoretical. [Canonical filtration bit and rank costs](research-audits/original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

For a finite arithmetic check at \(n=16,c=1\), take signs \((-1,1,-1,-1,-1,-1,-1,1,1,-1,-1,-1,-1,1,-1,1)\) in increasing coefficient order. Exact arithmetic modulo \(X^{16}+1\) gives common denominator \(17761\) for \((y-1)/2\), \(N(y)=1\), and \(N(1+y)=163368480538624/315453121<(27/10)^{16}\). For \(N(z)=175415570277650636210176\), the rational center \(14521/384\) gives squared distance \(42735025/147456<(20/21)^2N(z)^{1/8}\). Recovering \(h\) as \(z/(1+1/y)\) agrees exactly with \(f\bar f\). These checks exercise the local congruence, both strict numerical hypotheses and the final identity on the same filter. The filtration and list-decoding complexity claims use their cited theorems.
