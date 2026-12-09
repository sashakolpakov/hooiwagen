# Polynomially growing normalized minima at the fixed affine pole

Alexander Kolpakov

Let \(n\) be dyadic, \(K=\mathbf Q(\zeta_{2n})\), \(R=\mathbf Z[\zeta_{2n}]\), and \(\pi=1-\zeta_{2n}\). The input is a split prime \(P=(p,\zeta_{2n}-a)\), in the coefficient metric \(q_0(y)=n^{-1}\operatorname{Tr}_{K/\mathbf Q}(y\bar y)\). Write \(\mu(P)=\min_{0\ne y\in P}q_0(y)\) and \(g(P)=p^{2/n}\). The fixed affine class consists of the integral \(z\) with \(\pi z-1\in P\), or equivalently \(z(a)=(1-a)^{-1}\bmod p\). Its minimum is denoted by \(\mu_{\rm aff}\).

For an absolute \(\delta>0\), there are polynomial-bit prime inputs in every sufficiently large dyadic degree for which \(\mu_{\rm aff}<\mu(P)\) and both squared minima divided by \(g(P)\) have order \(n^{1/2+\delta}\). The final construction proves this with two split-prime evaluation windows. A simpler full-degree binomial tower already gives
\[
   c\,n^{\log_2(17/16)}
     \ \le\ \mu_{\rm aff}/g(P)\ <\ \mu(P)/g(P),                     \tag{1}
\]
Both families have trivial ordinary ideal-class stabilizer. From \(p,a\) alone a deterministic polynomial-time algorithm on either family finds \(\mu(P)\), all its ties, and every affine word through \(\mu(P)\), including all affine minimizers. The families can be generated in zero-error expected classical polynomial time. A second algorithm needs only constant multiplicative accuracy for its scalar recognition and has bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) cost, where \(\beta\) is the written input length. Either algorithm may return no certificate on another prime. Every accepted certificate gives the stated exact physical lists on that prime.

The complete homogeneous lists in the reference metric come from the all-depth tower theorem. Here their use is to recover two lists in the original prime after a scalar metric perturbation, including the fixed nonzero affine class. The earlier subfield packet search used ordinary affine decoding in a bottom degree \(O(\log^2 n)\). In this construction the perturbed scalar acts in the full field of degree \(n\). [All-depth homogeneous lists](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md) · [Strict pole words from subfield packets](RECOVERING_STRICT_POLE_WORDS_FROM_SUBFIELD_PACKETS.md) · [Bounded-cofactor packet search](BOUNDED_COFACTOR_SUBFIELD_PACKET_SEARCH.md)

## The reference ideal and its complete balls

Define \(f_1=1\). At each dyadic degree \(m\ge2\), set \(f_m=(4+\zeta_{2m})f_{m/2}\), with \(f_{m/2}\) embedded by \(\zeta_m=\zeta_{2m}^2\). Set \(J=f_nR\) and \(\mu_J=\mu(J)\). At a quadratic step, write \(X=\zeta_{2m}\), \(Y=X^2\), and use the two lower packets \(u,v\in f_{m/2}\mathbf Z[Y]\). The new squared grade of \((4+X)(u+Xv)\) is
\[
 \frac9{17}\big(H[u]+H[v]\big)
 +\frac4{17}H[u+v]+\frac4{17}H[u+Yv],
 \qquad H=17q_0\ \text{on the lower field}.                         \tag{2}
\]
Indeed its two physical packets are \(4u+Yv\) and \(u+4v\). Any two of the four displayed readings recover both packets. A nonzero pair has at most one zero reading, and the other weights sum to at least one. A shortest single packet attains the bound. Thus
\[
 \mu_J=17^{\log_2 n},\qquad
 g(J)=16^{\log_2 n}\prod_{m=2,4,\ldots,n}(1+4^{-m})^{2/m}.          \tag{3}
\]
The product is bounded above and below by absolute positive constants. The determinant formula uses \(N_{\mathbf Q(\zeta_{2m})/\mathbf Q}(4+\zeta_{2m})=4^m+1\).

For each fixed \(T\ge1\), the reference ball \(q_0(y)\le T\mu_J,\ y\in J\), is deterministic polynomial-time enumerable including equality. In the all-depth theorem the two cheapest positive readings of costs \(a\le b\) and a parent of cost \(t\), all in units of the actual inherited minimum, satisfy \(t\ge b+(9/17)a\) when no reading vanishes. A zero reading permits reconstruction using one positive child of cost at most \(t\). The resulting tree has at most \(T^{\log 2/\log(26/17)}\) nonzero leaves. At each depth a single complete child list at the same cap suffices, and all pairs from that list can be tested. There are four readings and the bottom dimension is one. Equation (3) of the all-depth theorem therefore bounds every list and all rejected pair trials by \(n^{O_T(1)}\) times polynomial bit work. This is used only in the exact reference metric (2). [Tree bound and cost of all pair trials](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md#pricing-every-reconstruction-and-every-rejection)

## Recovering and checking the scalar from the prime

Fix an absolute positive integer \(L\) and put \(H=2(L+1)\). Enumerate all split prime ideals \(Q_0\) over odd primes \(p_0\le n^L\) and all \(0\le j<n\). Scanning the polynomial ranges of primes and roots suffices. Compute as fractional ideals
\[
    D=\pi^{-1}P,\qquad U=P/(\pi^{j+1}Q_0 J).
\]
Each trial seeks one \(\theta\) such that
\[
 (\theta)=U,\qquad
 b=\tfrac12 q_0(\theta),\qquad
 b\le|\sigma\theta|^2\le4b\quad\text{for every }\sigma,\qquad
 b\mu_J\ge n/4.                                                      \tag{4}
\]
Use HNF for ideal equality and exact total nonnegativity tests in the real subfield for the two closed inequalities, for example positive semidefiniteness of the rational trace-form matrices. The last comparison is rational.

One method lists \(U\) up to \(\frac52(NU)^{2/n}\) in the canonical coefficient metric, trying each nonzero vector in the list. If \(x\) generates \(U\) and its squared embedding values lie between \((1-\varepsilon)Y^2\) and \((1+\varepsilon)Y^2\), then \(q_0(x)/(NU)^{2/n}\le(1+\varepsilon)/(1-\varepsilon)\). In particular \(\varepsilon\le1/4\) and sufficiently large \(Y\) supply (4) and inclusion in the list. Use the complete unary ball theorem and amplify its completeness probability over the polynomial number of trials. Output certification below uses exact arithmetic for each returned candidate. [Complete unary \(5/2\) ball and its computational model](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

A deterministic method works with arbitrary embedding arguments when \(\varepsilon\le2^{-n-8}\). Form \(V=U\bar U\) and put \(d=(NU)^{2/n}\). For \(v\in V\setminus\{0\}\), ideal containment \((v)\subseteq V\) and AM–GM give \(\sqrt{q_0(v)}\ge (NV)^{1/n}=d\). The unknown \(h=x\bar x\) belongs to \(V\). The same \(d\), the geometric mean of the \(|\sigma x|^2\), lies between their two stated bounds, so \(\sqrt{q_0(h-d)}\le4\varepsilon d\). Compute a rational \(d'\) within \(2^{-n-6}d\) of \(d\) by root approximation of an explicit positive rational. Use LLL and nearest-plane rounding in \(V\) to the target \(d'\cdot1\). With \(3/4\)-LLL every Gram–Schmidt length is at least \(2^{-(n-1)/2}\|b_1\|\). Rounding is correct within half the smallest such length, giving a decoding radius of at least \(2^{-(n+1)/2}\lambda_1(V)\). Thus the true \(h\) is recovered under the stated precision.

On every trial check \(h=\bar h\), total positivity, and \((h)=V\). Apply deterministic prescribed generation to the pair \(U,h\), clearing a rational denominator of \(U\) and multiplying \(h\) by its square when needed. Verify \((\theta)=U\) and \(\theta\bar\theta=h\). Any two solutions differ by a unit of house one, hence by a signed power of \(\zeta_{2n}\). A single solution yields the same ideal \(\theta J\) and passes the same tests (4). All normal forms, rational target approximations and ideal products have polynomial written height on failed as well as successful trials. The number field degree and the exponent \(j+1\le n\) are included in this bound. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

## A homogeneous witness certifies both physical lists

For a trial passing (4), set \(B=16H^2b\mu_J\). Compute the complete reference list through
\[
                     q_0(y)\le (4H+1)^2\mu_J,\qquad y\in J .          \tag{5}
\]
Form \(z=\theta y\) for the homogeneous branch, retaining \(0\ne z\in P\) with \(q_0(z)\le B\). Form \(z=\pi^{-1}+\theta y\) for the affine branch, retaining just \(z\in R\), \(z-\pi^{-1}\in D\), \(q_0(z)\le B\). All three affine checks are exact. In particular \(D\) is usually a proper subideal of \(\theta J\).

Every homogeneous and affine word through \(B\) occurs. Indeed \(P\subset D=\theta\pi^j Q_0 J\subseteq\theta J\). For an affine word use \(y=(z-\pi^{-1})/\theta\). Since \(\pi^{-1}=(1+\zeta+\cdots+\zeta^{n-1})/2\), the triangle inequality and (4) give
\[
     \sqrt{q_0(y)}
       \le \big(\sqrt B+\sqrt n/2\big)/\sqrt b
       \le (4H+1)\sqrt{\mu_J}.
\]
For a homogeneous word the \(\sqrt n/2\) term may be omitted. If the homogeneous list is empty, continue the trial scan. Otherwise take the least of its positive grades and filter both lists at that grade. This is the true \(\mu(P)\), with every tie, and the complete affine ball through it. An empty filtered affine list certifies \(\mu_{\rm aff}>\mu(P)\). A nonempty filtered list gives \(\mu_{\rm aff}\) and all affine minimizers. This physical acceptance test applies even when the supplied prime arose from an unrelated construction.

The threshold in (5) depends only on \(L\). Its reference list can be computed once for all the trials. Each accepted or rejected scalar involves at most this many membership and exact cost tests. Thus the scalar acquisition bounds above include recognition, witness recovery, ties and every failed trial. An ideal denominator of polynomial bit length and the binary cap bound the coefficient lengths of every scalar returned by the quantum list. For the deterministic route one can apply LLL in the ordinary integral coordinates after clearing the same denominators. All physical outputs have integer coefficient height bounded by their displayed squared grade.

## Constructing strict inputs and measuring their minima

Choose \(L\) an effective absolute integer large enough that every sufficiently large dyadic \(n\) has an odd prime \(p_0\equiv1\bmod 2n\) through \(n^L\). Effective Linnik and the polynomial scan used above supply such a prime and a degree-one factor \(Q_0\). Put \(k=L+1\), \(M=Q_0J\), \(u=\mu(M)\). For large enough \(n\), \(\binom nk>p_0\). Two different \(k\)-subsets of the power basis have the same sum in \(R/Q_0\). Their difference \(s\ne0\) belongs to \(Q_0\) and has house at most \(2k=H\). Multiplication by \(s\) on a shortest word of \(J\) gives
\[
                          \mu_J\le u\le H^2\mu_J .                   \tag{6}
\]
Compute all words of grade \(u\) by the complete reference ball at \(H^2\mu_J\) and the test \(y\in M\). Let \(j\) be the largest integer for which \(\pi^j M\) contains one of these words, say \(w\). It satisfies \(0\le j<n\) since \(\pi^nM=2M\), which has minimum \(4u\). Since no minimizer belongs to \(\pi^{j+1}M\), all its nonzero words have integral grade at least \(u+1\). All these steps are deterministic polynomial time with the fixed \(L\). [Effective least-prime bound](https://doi.org/10.4064/aa150-1-4)

Apply the narrow-archimedean sampler to the integral ideal \(\pi^{j+1}M\) with constant target at every embedding. It returns \(x\in K^\times\) and a prime \(P=x\pi^{j+1}M\) of prime rational norm \(p>n^L\). Request
\[
 (1-\varepsilon)Y^2\le|\sigma x|^2\le(1+\varepsilon)Y^2,\qquad
 \varepsilon\le\min\!\big(2^{-n-8},1/[16(u+1)]\big),\qquad
 \sqrt n/(2Y)\le1/[16\sqrt{u+1}].                                  \tag{7}
\]
Here \(Y^2\) can be taken as \((N(x))^{2/n}\), the geometric mean of the squared sizes. The sampler's multiplicative distortion bound implies (7) after tightening its tolerance by a constant factor. Since the ideal norm is known, increasing the lower prime norm ensures the displayed lower bound on \(Y\) and \(b\mu_J\ge n/4\). The necessary logarithms are polynomial in \(n\). The sampler is zero-error expected classical polynomial time, and the output \(p,a\) has polynomial bit length. No archimedean argument constraint is imposed. [Unconditional narrow sampler and verified prime output](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

Now \(xw\in D\setminus P\). The inclusion \(D\subset\pi^{-1}R\) induces an injective map \(D/P\longrightarrow\pi^{-1}R/R\) because \(D\cap R=P\). The map is surjective since both groups have order two. Thus \(z_*=\pi^{-1}+xw\) belongs to \(R\) and \(\pi z_*-1\in P\). Every nonzero homogeneous word has grade at least \((1-\varepsilon)Y^2(u+1)\), while
\[
 q_0(z_*)/Y^2
   \le\big(\sqrt{(1+\varepsilon)u}+\sqrt n/(2Y)\big)^2
   < (1-\varepsilon)(u+1).                                         \tag{8}
\]
For instance the middle expression is less than \(u+1/4\), and the last is at least \(u+15/16\) under (7). This is strict on the actual integral affine class.

For the solver, \(\pi xw\in P\setminus\{0\}\) supplies a homogeneous witness of cost at most \(16bu\) when \(\theta=x\) in (4), since the house of \(\pi\) is at most two. It stays inside \(B\) by (6). The deterministic norm recovery yields the same \(b\) for every prescribed generator. The charged reference list therefore accepts regardless of how large the deepest exponent \(j\) is. The exponent \(j\) separates the two actual first grades. Bound (6) suffices for the reference search. For the broader quantum scalar search, (8) uses only the accuracy and scale depending on \(u\) in (7).

For every integral affine word, \(z-\pi^{-1}=xv\) for some \(0\ne v\in\pi^j M\). Thus \(\sqrt{q_0(z)}\ge Y\sqrt{(1-\varepsilon)u}-\sqrt n/2\), giving \(\mu_{\rm aff}\ge Y^2u/4\). Finally
\[
  g(P)=Y^2(2^{j+1}p_0)^{2/n}g(J)\le 4p_0^{2/n}Y^2g(J).
\]
Since \(p_0\le n^L\), equations (3), (6) and (8) prove (1). In particular a binary-large prime norm does not by itself account for the growing ratio.

The ordinary class of both \(P\) and \(D\) equals \([Q_0]\), since the other factors are principal. Suppose an involution \(\delta\ne1\) fixes that class. Write \(Q_0/\delta Q_0=(v)\). The norm-one element \(\psi=v/\bar v\) has divisor \((1-\mathrm{conj})(1-\delta)Q_0\), which is nonzero because the prime splits completely. For \(\delta=\mathrm{conj}\) the two exponents are \(2,-2\). Every other involution gives four distinct places. The denominator ideal of \(\psi\) has norm at most \(p_0^2\). The Frobenius-at-three separation for a nonroot norm-one element gives \((3/2)^n\le (N\operatorname{den}\psi)^4\le p_0^8\), impossible for large \(n\). Every nontrivial subgroup of the finite dyadic Galois group contains an involution, proving trivial stabilizer. This supplies strictly winning examples outside all ordinary proper-subfield extension classes. Coverage requires a chart in the stated defect bank and a nonzero physical word inside the verified cap. [Frobenius denominator inequality](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#ordinary-ideal-class-and-its-full-stabilizer)

## Transferring an integral-grade reference and its first shell

The same test applies to any input-computable reference fractional ideal \(M\) with \(q_0(M)\subseteq\mathbf Z\), known minimum \(u\), and a complete list through \(25u\). Take \(U=P/(\pi^{j+1}M)\) and use \(H=1,\ J=M,\ \mu_J=u\) in (4)–(5). The two occurrence checks for an affine word are still \(z\in R,\ z-\pi^{-1}\in D\), regardless of the integrality of the reference coordinates. On the construction \(P=x\pi^{j+1}M\), the witness \(\pi xw\) certifies \(B=16bu\). If \(M\) is fractional, one can use the prime sampler on any integral scaling \(c\pi^{j+1}M\) by a positive rational integer \(c\), and absorb \(c\) into \(x\). Choosing the prime norm high enough restores (7). Only the bit length of \(c\) is charged.

For just the optimal strict pole and its ties a complete reference **first shell** suffices at the finer accuracy (7). Compute the deepest \(j\) from this shell. In a trial presentation with a verified lower bound \(\ell\le\min_\sigma|\sigma\theta|^2\), enumerate exactly the first words \(v\in\pi^j M\) for which \(\pi^{-1}+\theta v\in R\), and let \(s\) be the smallest original grade observed. If the set is empty, the certificate fails. Every other affine word with \(q_0(v)>u\) has
\[
         q_0(\pi^{-1}+\theta v)
            \ge \big(\max(0,\sqrt{\ell(u+1)}-\sqrt n/2)\big)^2 .
\]
All nonzero homogeneous words have cost at least \(\ell(u+1)\) by the defining property of \(j\). Check that \(s\) is strictly below the displayed bound. This certifies \(s=\mu_{\rm aff}<\mu(P)\) and all attaining words using just the first shell. On (7) the test passes with \(\ell=(1-\varepsilon)Y^2\), which can be checked exactly by comparisons of real algebraic numbers. Indeed
\[
 \sqrt{(1-\varepsilon)(u+1)}-\sqrt{(1+\varepsilon)u}
 =\frac{1-\varepsilon(2u+1)}
  {\sqrt{(1-\varepsilon)(u+1)}+\sqrt{(1+\varepsilon)u}}
 >\frac{1}{4\sqrt{u+1}}>\frac{\sqrt n}{Y}.
\]
Here \(Y^2=(NU)^{2/n}\) is available from the trial ideal. A prescribed generator with the same \(\theta\bar\theta\) gives the same bound. The first-shell certificate reports \(\mu_{\rm aff}\) and all its ties. The larger reference ball additionally returns \(\mu(P)\) and every affine word through \(\mu(P)\).

## Both original minima above the square-root scale

There is an absolute \(\delta>0\) and a second deterministically decoded family with
\[
            \mu_{\rm aff}/g(P),\ \mu(P)/g(P)
                         =\Theta(n^{1/2+\delta}),\qquad
            \mu_{\rm aff}<\mu(P).                                    \tag{9}
\]
The split-window construction supplies the reference, with longer windows to price its full \(25u\) ball. We give the changes needed for that larger radius. [Two reciprocal split-prime windows](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)

Fix \(T=25\) and a sufficiently large absolute dyadic \(m\). Put \(e=n/m,\ d=m/2,\ \eta=\zeta^e,\ R_m=\mathbf Z[\eta]\), and \(\xi=(d+2)/(2d+2)=1/2+1/(m+2)\). For a prime \(p_0\equiv1\bmod 2n\) and an order-\(2n\) residue \(\omega\), set \(\beta_0=\omega^e\), \(\vartheta=\omega^{2m}\) and
\[
  A=(p_0,\eta-\beta_0)(p_0,\eta-\beta_0^{-1}),\qquad
  v=p_0^{4/m},\qquad E=\mu(A).
\]
The lower degree \(m\) is fixed. As in the window construction, \(v\le E\le4mv\), and the nonzero squared separation of \(A^{-1}\) is at least \(1/v\). In the upper field take the product \(S\) of primes at sites \(\omega\vartheta^l\) for \(1\le l\le TE+1\) and \(\omega^{-1}\vartheta^l\) for \(1\le l\le TE\). Put \(M=S/\bar S\). For \(2(TE+1)<e\) the supports are disjoint and \(AR\subseteq M\subseteq A^{-1}R\). Also \(M\bar M=R\), \(g(M)=1\) and \(q_0(M)\subseteq\mathbf Z\), since the normalized trace of any \(y\bar y\in R\) is its constant power-basis coefficient.

The exact criterion
\[
        2\big(2m(TE+1)+1\big)
           \big(1+4\sqrt{2TEv/e}\big)^d<e                           \tag{10}
\]
forces every word of \(M\) through \(TE\) into \(AR\). In detail, for a nonintegral \(y=\sum_{j<e}\zeta^j y_j,\ y_j\in A^{-1}\), the only nonzero evaluations of \(p_0y\bmod p_0R\) lie at reciprocal sites, and at least one such evaluation is nonzero. Inverse Fourier transformation in the two fibers expresses the residue of the integral element \(p_0(y_j+\bar y_j)\) at \(\eta=\beta_0\) as a nonconstant polynomial in \(\omega^j\). Its powers are \(2ml-1\) for \(1\le l\le TE\) and \(2ml+1\) for \(1\le l\le TE+1\), distinct and positive. The reciprocal sites in the first fiber come from the shorter positive window in the opposite fiber, giving the stated endpoints. Each value occurs at most \(2m(TE+1)+1\) times. At least \(e/2\) of the \(y_j\) have squared grade at most \(2TE/e\). Their real traces \(y_j+\bar y_j\) lie in the dimension-\(d\) lattice \(A^{-1}\cap K_m^+\) and have grade at most \(8TE/e\). Packing permits at most \((1+4\sqrt{2TEv/e})^d\) values there. This contradicts (10). An integral word of squared grade at most \(TE\) has at most \(TE\) nonzero packets. The \(TE\) consecutive positive checks in each fiber form a full-column-rank Vandermonde system on those packets, placing every packet in \(A\). The reverse inclusion \(AR\subseteq M\) now gives equality of both balls and \(u=\mu(M)=E\).

Set \(c=(1024T^2m^2)^{-1}\) and \(X=(c e^\xi)^{m/4}\). The effective split-prime interval theorem used in the reference supplies \(p_0\in[X,2X]\) for all sufficiently large \(n\), choosing fixed \(m\) large enough for its absolute threshold. The scan of primes and all possible \(\omega\) is polynomial in \(n\). Then \(ce^\xi\le v\le2ce^\xi\). Since \(v/\sqrt e\to\infty\), the left side of (10) for large \(e\) is at most
\[
  40m^2T(32Tm)^d\,v^{d+1}e^{-d/2}
       \le 80m^2Tc(64Tmc)^d e < e .
\]
The disjointness test also holds. Compute the complete ball of \(A\) through \(TE\) in fixed dimension, for example using one closest representative to zero in each class modulo \(b'A\) for \(b'>2\sqrt T\). Every word of \(AR\) in the ball has at most \(T\) occupied packets. Exact sums of packet grades, enumeration of the at most \(T\) positions and the constant-size bottom list give the full \(M\)-ball in \(n^{O_{m,T}(1)}\) deterministic bit time. Either fix the first eligible \(p_0,\omega\) by a public ordering or try the whole polynomial bank in the prime decoder.

Apply the integral-grade transfer above. The sampler and all \(n\) dyadic trials have polynomial written height since \(\log N S=O_m(E\log n)\) and \(p_0 M\subset R\) clears the reference denominator. As \(g(M)=1\), \(Y^2\le g(P)=Y^2 2^{2(j+1)/n}\le4Y^2\). The lower and upper physical bounds are fixed multiples of \(Y^2 E\), proving (9) with \(\delta=1/(m+2)\). The ordinary class \([P]=[M]\) has trivial stabilizer. The positive support of \(M\) has odd size \(2TE+1\), so no nontrivial element of the dyadic Galois group preserves it in its free action on the split sites. If \(M/\sigma M\) were principal it would have a norm-one generator by the real-unit signature theorem. Its nontrivial denominator has norm at most \(p_0^{2(2TE+1)}=\exp(o(n))\), violating the Frobenius bound since \(p_0\ne3\). This proves the same class assertion with the enlarged windows. [Split-prime supply and the distinct classes](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#choosing-the-prime-at-fixed-lower-degree) · [Signature and denominator bounds](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#ordinary-ideal-class-and-its-full-stabilizer)
