# Recovering a half-degree line from the conjugate ratio of a word

Let \(K=\mathbb Q(\zeta_{2n})\), where \(n\ge4\) is a power of two, \(R=O_K\), \(\tau\zeta=-\zeta\), and \(F=K^\tau\). A marked rank-one Gram matrix gives a fractional ideal \(I\) and a totally positive \(\alpha\in K^+\) with \(q(x)=\operatorname{av}(\alpha x\bar x)\). The arithmetic and geometric means \(\operatorname{av},\operatorname{GM}\) are over all complex embeddings. One obtains the chart by taking the scalar orbit of any nonzero rational vector and solving for \(\alpha\) with the trace pairing. The normalized coefficient metric gives \(R\) covolume one. [Marked chart and evaluation lemma](TRACE_BOUND_EXACT_SVP.md)

For \(0\ne x\in I\), define
\[
 b=\alpha x\bar x,\qquad A=(x)I^{-1},\qquad
 D=\frac{\tau A}{A+\tau A},\qquad \delta=(ND)^{1/n}.
\]
Here \(D\) is an integral ideal. Write \(\ell=\log\sigma(b/\tau b)\) for a uniformly random embedding \(\sigma\), and let \(\ell'\) be an independent copy. The mean of \(\ell\) is zero. Set
\[
       \mathcal P(xF)=\delta^2
                    \exp\!\left(\frac14\mathbb E|\ell-\ell'|\right).
       \tag{1}
\]
Both factors depend only on the line. Replacing \(x\) by \(xf\), \(f\in F^\times\), multiplies \(A,\tau A\) by the same principal ideal and \(b,\tau b\) by the same totally positive number. Changing the original rank-one chart also preserves (1).

**Line and shortest-vector theorem.** For every fixed \(c<2\), an algorithm on the marked Gram alone outputs a bounded list of \(F\)-lines containing every line with \(\mathcal P\le c\). Its expected quantum time is \(n^{O_c(\log n)}\operatorname{poly}(\beta)\), where \(\beta\) is the input bit length. Applying it to saturated children down the standard dyadic tower gives an exact shortest vector whenever one minimizing word satisfies this bound at every edge in its own restricted metric. It returns every shortest vector if every minimizing word satisfies the tower condition. The ideal divisor, scalar Hermitian value and embedding distribution may all be unknown.

## Two residues for a complex ratio

Put \(a=x/\tau x\) and \(U=I/(\tau I)\), so \(NU=1\) and
\[
        (a)=U\,\frac{\tau D}{D},\qquad D+\tau D=R.
        \tag{2}
\]
The identities follow by taking the minimum of the two exponents at every prime. The unique dyadic prime \(\mathfrak p=(\pi)\), \(\pi=1-\zeta\), occurs in neither \(D\) nor \(\tau D\). At this prime \(U_{\mathfrak p}=R_{\mathfrak p}\), and \(\tau\) acts identically on \(R_{\mathfrak p}/2R_{\mathfrak p}\) by the power basis and localization. Writing \(x=\pi^v u\) with \(u\) a local unit yields \(a\equiv(\pi/\tau\pi)^v\bmod 2R_{\mathfrak p}\). The global unit \(\pi/\tau\pi\) has square one modulo \(2R\), since \(\pi^2-(\tau\pi)^2=-4\zeta\) and \(v_{\mathfrak p}((\tau\pi)^2)=2\). Try \(v\bmod2=0,1\). For each choice lift the indicated residue to \(r\in U\): choose an odd integer \(b_0>0\) clearing the denominators of \(U\). Then \(b_0U+2R=R\), so integer linear algebra finds \(s\in b_0U\) with \(s\equiv b_0(\pi/\tau\pi)^v\bmod2R\). Set \(r=s/b_0\).

On the true trial,
\[
                         a-r\in 2U D^{-1}.                           \tag{3}
\]
At \(\mathfrak p\) this is the constructed congruence. At every other prime, 2 is a unit, \(r\in U\subseteq UD^{-1}\), and (2) puts \(a\) in \(UD^{-1}\). This extends the local residue calculation to a word ratio with arbitrary odd denominators. [Real-ratio residue](RATIO_TO_SUM_FILTER_ACQUISITION.md) · [Asymmetric ideal of a word ratio](SLOPE_IDEAL_DESCENT.md)

## A polynomial whose roots give the lines

Fix \(k\ge1\), put \(d=k+1\), and form the public rank-\(d\) module
\[
      M=\bigoplus_{j=0}^k(2U)^{-j}(T-r)^j.
\]
By (3), \(M(a)\subseteq D^{-k}\), even though the algorithm never constructs \(D\). Let \(m\in K^+\) be known, totally positive and of geometric mean one, and let \(w_0,\ldots,w_k\) be positive rationals. For the expansion \(P=\sum_j c_jT^j\) give \(M\) squared norm
\[
       \operatorname{av}_\sigma\sum_{j=0}^k
            |\sigma c_j|^2\,\frac{(\sigma m)^j}{w_j}.
\]
The Gram is rational by the trace formula. Translation by \(r\) has triangular determinant one. The ideal factors have norms \(2^{-nj}\), and \(\operatorname{GM}m=1\). Thus, writing \(\operatorname{nd}\) for covolume to the reciprocal integer dimension,
\[
       \operatorname{nd}(M)^2
           =2^{-k}\left(\prod_{j=0}^k w_j\right)^{-1/d}.
\]
At an embedding put \(L=\log(|\sigma a|^2/\sigma m)\). The squared norm of evaluation is \(\sum_jw_j e^{jL}\). The first nonzero canonical filtration term of \(M\) vanishes at \(a\) if
\[
  2\log\delta-\log2+
  \frac{1}{k}\left[
   \mathbb E\log\sum_{j=0}^k w_j e^{jL}
      -\frac1d\sum_{j=0}^k\log w_j\right]<0 .                     \tag{4}
\]
Indeed the term is semistable, stable under the scalar action, and has normalized determinant at most \(\operatorname{nd}(M)\). If evaluation there is nonzero, the quotient by its saturated kernel has field rank one and normalized determinant at most that of the term by multiplicativity of covolumes. The image has normalized determinant at least \(\delta^{-k}\), as a nonzero ideal contained in \(D^{-k}\). Multiplying the embeddingwise evaluation norms on the rank-one quotient contradicts (4). [Proof for integral output](TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

Take \(m=(\tau\alpha)/\alpha\). Then \(L=\ell\) for the unknown word. Equal weights already suffice, with \(k\) large at fixed slack, when
\[
                  \delta^2\operatorname{GM}\max(1,b/\tau b)<2.       \tag{5}
\]
Allowing a fixed menu of weights gives (1).

## Choosing the weights without knowing the word

Let \(Q(u)\) be the nondecreasing quantile function of \(\ell\), with \(u\) uniform on \((0,1)\). For the proof choose \(q_i=Q(i/d)\) for \(1\le i\le k\), \(t_0=0\), \(t_j=-\sum_{i=1}^j q_i\), and temporarily write \(\log w_j=t_j\). For \(j(u)=\lfloor du\rfloor\), consecutive terms cross at \(q_i\), so \(j(u)\) maximizes \(t_j+jQ(u)\), including ties. Each index has measure \(1/d\). Hence
\[
\begin{split}
 \frac{\mathbb E\log\sum_j e^{t_j+j\ell}-d^{-1}\sum_jt_j}{k}
 &\le \frac{\log d}{k}+\int_0^1\frac{j(u)}{k}Q(u)\,du\\
 &\le \frac{\log d+\mathbb E|\ell|}{k}
             +\frac14\mathbb E|\ell-\ell'|.                        \tag{6}
\end{split}
\]
Here \(|j(u)/k-u|\le1/k\). Integrating \(Q(u)-Q(v)\) over \(0<v<u<1\), and using \(\int Q=0\), gives \(\int_0^1uQ(u)\,du=\mathbb E|\ell-\ell'|/4\). For any proposed weights the maximum is at least its term at \(j(u)\). The same identity then gives the reverse asymptotic bound up to \(\mathbb E|\ell|/k\). Thus (6) optimizes the limiting estimate among embedding-independent diagonal weights at this \(m\).

The algorithm uses no quantile oracle. Jensen's inequality gives \(\mathbb E|\ell|\le\mathbb E|\ell-\ell'|\). Under (1) with \(c<2\), this is at most \(4\log2\), since \(ND\ge1\). Each interior quantile has \(|q_i|\le4d\log2\) by Markov's inequality, using either tail. Consequently \(|t_j|\le4kd\log2\). Choose a fixed \(k=k(c)\) with \((\log d+4\log2)/k<\tfrac12\log(2/c)\). Enumerate a fixed finite grid of positive dyadic rationals covering the weight interval such that some tuple satisfies \(\max_j|\log w_j-t_j|<k\log(2/c)/8\). Changing these logarithms by at most \(\eta\) changes the bracket in (4) by at most \(2\eta\). Thus some trial obeys (4) for each qualifying word. Both \(k\) and the number of trials depend only on the fixed slack. For \(c\le1\) the same algorithm at any fixed larger \(c<2\) suffices.

For each residue and weight tuple compute the first canonical term and factor one nonzero polynomial in it over \(K\). Keep roots \(a\ne0\) satisfying \(a\tau a=1\). For each such root the rational kernel of \(z\mapsto z-a\tau z\) is an \(F\)-line. It is spanned by \(1+a\) if \(a\ne-1\) and by \(\zeta\) if \(a=-1\). Its intersection with \(I\) is the saturated child in the actual input. There are at most \(k\) roots per trial. All roots, kernels and child Grams are computed exactly.

For a rational cutoff the list can be filtered to precisely the lines satisfying (1). Recover \(D=(R+(a)U^{-1})^{-1}\) by (2) and put \(t=a\bar a/m\). In the distinguished real embedding,
\[
   \mathcal P^{4n^2}=(ND)^{8n}
           \prod_{\sigma,\rho}\max\{\sigma t/\rho t,\rho t/\sigma t\}.
\]
All factors lie in the same explicit Galois field. Exact real-algebraic comparisons select the larger factor, and multiplying \(n^2\) factors has polynomial bit cost in the written data. The last comparison is with \(c^{4n^2}\).

## Recursion, supplied norms and cost

For a line \(wF\) use \(I'=w^{-1}I\cap F\) and \(\alpha'=(\alpha w\bar w+\tau(\alpha w\bar w))/2\). If \(x=wf\), its child Hermitian value is \(b'=(b+\tau b)/2\), and its new cofactor satisfies \(A'^{-1}=A^{-1}\cap F\). Every energy on the child equals the corresponding original energy. In degree two, Gauss reduction or exact planar enumeration returns every shortest word. Thus a covered minimizing path suffices for search, and coverage of every minimizing path suffices for listing the shell.

Take an incumbent \(B\) from an input basis vector. At each child with Gram \(G_C\), discard it if \(g(C)=(\det G_C)^{1/\dim C}>B\). In a rank-one ideal AM–GM gives \(q(z)\ge g(C)\) for every nonzero word \(z\). After scaling the original rational Gram and \(B\) to an integral metric, HNF saturation and LLL reduction in original coordinates keep surviving child descriptions polynomial in the original bit length. Indeed their Gram determinants are at most \(B^{\dim C}\), their reduced basis lengths are controlled by that determinant and the positive integer prefix Gram determinants, and the inverse original Gram bounds their coordinates. Recreate the fresh field chart and metric from each reduced child to prevent intermediate factor heights from compounding with depth. Branching is constant at fixed \(c\), and depth is \(\log_2 n\). Corollary 9.9 supplies the filtration and a certificate at fixed ring rank \(d\), or reports failure. Repeating until it supplies a certificate gives the stated expected cost. The shortest-vector conclusion uses the coverage promise. [Child basis bound](BINARY_FORM_DESCENT.md#descent-and-total-running-time) · [Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L385) · [Bit and success parameters](research-audits/original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

**Prescribed norm.** Given \(h=x\bar x\), take \(m=h/(\tau h)\) and all weights equal to one. Then \(L=0\) at every embedding and (4) reduces exactly to
\[
                    (k+1)(\delta^2/2)^k<1.                         \tag{7}
\]
The ratio and its line are found if \((ND)^{2/n}\le c<2\), at arbitrarily large norm of the common factor \(A+\tau A\). Verify \(a\bar a=m\) when retaining roots. On \(wF\), require \(h'=h/(w\bar w)\in F^+\) and continue with that value and \(I'\). Use \(q_h(z)=\operatorname{av}(z\bar z/h)\), with cap one, for the same child-height argument. At degree two the terminal Gaussian ideal is principal. The input gives \(X=|N_K h|^{1/2}/NI\), equal to \(NA\) at any solution. Successive extensions \(A'R\mid A\) give \(NA_{\rm term}\le X^{2/n}\). For a Gaussian ideal generator \(u\), test whether \(h'/(u\bar u)\) is an integer between \(1\) and \(X^{2/n}\) before enumerating the corresponding Gaussian integer disk. Thus terminal work on every branch is \(O(1+X^{2/n})\) times polynomial arithmetic, including exact boundary and lifting checks. This is polynomial for prescribed norms of shortest words, since \(X^{2/n}\le\mu/g(I)\le n\) by AM–GM and Minkowski's cube bound. For general supplied norms the terminal work must be included. The asymmetric gate can be combined with the input-support criterion that removes conductor-fixed primes. [Dyadic prescribed norms](DYADIC_NORM_SUPPORT.md)

## Comparison with the binary-form child determinant

Write \(\epsilon=v_{\mathfrak p}(A)\bmod 2\). The saturated child is \(C=I\cap xF=x(A^{-1}\cap F)\). At odd primes \(K/F\) is unramified, and \(A'=(A^{-1}\cap F)^{-1}\) has the minimum upstairs exponent. At the unique prime above two its exponent is \(\lfloor v_{\mathfrak p}(A)/2\rfloor\). Thus \(A+\tau A=(A'R)\mathfrak p^\epsilon\). Applying the ideal determinant formula to parent and child gives
\[
  \frac{g(C)}{g(I)}
    =\delta^2\,2^{2\epsilon/n}
         \exp\bigl(\mathbb E\log\cosh(\ell/2)\bigr).               \tag{8}
\]
Indeed \(g(I)=\operatorname{GM}(b)/(NA)^{2/n}\), \(g(C)=\operatorname{GM}((b+\tau b)/2)/(N_F A')^{4/n}\), and \(NA=ND\,(N_F A')^2 2^\epsilon\).

For binary entropy \(H(u)=-u\log u-(1-u)\log(1-u)\), one has \(uQ(u)+H(u)\le\log(1+e^{Q(u)})\) and \(\int_0^1H(u)\,du=1/2\). Hence
\[
    \frac14\mathbb E|\ell-\ell'|+\tfrac12
          \le \log2+\mathbb E\log\cosh(\ell/2).
\]
It follows that \(\mathcal P(xF)\le (2/\sqrt e)\,2^{-2\epsilon/n}g(C)/g(I)\). Every fixed-slack \(\sqrt e\) child-determinant hypothesis from binary-form descent implies the current one. Also \(\mathbb E|\ell-\ell'|\le2\mathbb E|\ell|\), so (1) includes the fixed-slack maximum criterion (5). [Binary-form child list](BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

## A bound using only the Hermitian values and the parent determinant

Let \(B_1,B_2\) be independent draws from the multiset of positive embeddings of \(b\). Then
\[
     \boxed{\ \mathcal P(xF)\le
             \frac{\exp\!\bigl(\mathbb E\log\max(B_1,B_2)\bigr)}{g(I)}\ }. \tag{9}
\]
In fact \(ND\le NA\), and \((NA)^{2/n}=\exp(\mathbb E\log B_1)/g(I)\). Set \(T_\sigma=\log\sigma b\). For independent uniform \(\sigma,\rho\) the triangle inequality gives
\[
   \mathbb E|\ell-\ell'|\le
       \mathbb E|T_\sigma-T_\rho|
      +\mathbb E|T_{\sigma\tau}-T_{\rho\tau}|
       = 2\mathbb E|\log B_1-\log B_2|.
\]
Finally \(\max(s,t)=(s+t+|s-t|)/2\). Equality in the first estimate holds for \(A+\tau A=R\), and in the triangle inequality when \(\tau\) reverses the embedding ranks up to ties. Thus (9) applies even if only the empirical law of the scalar \(b\), without its pairing information, is controlled.

**Combining a scalar list and a line list.** Fix \(C_0<2\). Suppose that for every rank-one node and every word at a cap \(B\le C_0g(I)\), either a specified input algorithm puts its scalar \(b\) on a bounded list, or the right-hand side of (9) is at most a fixed \(c<2\). Run both lists at every node. A reported scalar can be completed by the existing prescribed-norm algorithm since \(X^{2/n}=\operatorname{GM}(b)/g(I)\le B/g(I)\le C_0<2\). Check positivity, ideal membership, mean and the original word equation in these calls. For the line branch, every rank-one parent is semistable: its first canonical term is preserved by the irreducible scalar isometry, hence spans the parent. Every nonzero sublattice, in particular the saturated child, has \(g(C)\ge g(I)\). Thus \(B/g(C)\le C_0\), and the same alternative applies to every surviving word without increasing the cap. At degree two enumerate the cap in the planar Gaussian child. The number of leaves is polynomial at fixed margins, and faithful saturation preserves all energies. This proves complete ball recovery in \(n^{O(\log n)}\operatorname{poly}(\beta)\) whenever the scalar lists and their completions have this cost, with their stated error guarantees. Each word may take a different branch. [Prescribed-norm completion at a fixed ratio below two](DYADIC_NORM_COMPLETION.md)

## A strict separation on the complete shortest shell

Take \(n=32,\ p=12289,\ \omega=563\) and \(P=(p,\zeta-\omega)\). Give \(I=P^{-1}\) the coefficient metric, scaled by \(p^2\) if an integral Gram is requested. Exact nearest-integer rounding in all \(p\) cosets \(I/R\) gives unscaled minimum one and strictly larger minimum \(21343/12289\) outside \(R\). Thus the 64 signed powers of \(\zeta\) are the full shell. They lie on exactly two \(F\)-lines. For each one \(A=P,\ D=\tau P,\ \ell=0,\ \epsilon=0\). The ratios in (1) and (8) both equal \(p^{1/16}=1.80133623\ldots\), strictly between \(\sqrt e\) and 2. Every winning child passes (1) and exceeds the earlier determinant cutoff. These children are copies of \(O_F\) with the coefficient metric, up to the original common scale, so all subsequent edges pass. At \(p=7937,\omega=151\), the axis child gives a second strict example, with ratio \(1.75278449\ldots\). Nonintegral words also attain the minimum there.

The following calls use the existing exact coset checker. The cosets are multiples of \((1,\omega^{-1},\ldots,\omega^{-31})/p\) modulo \(\mathbb Z^{32}\): multiplying by \(\zeta-\omega\) gives an integral vector, and the \(p\) distinct classes exhaust the index. Signed rotation partitions the nonzero residues into orbits of size 64, giving 192 and 124 orbits respectively. [Exact centered enumeration](../code/experiments/odd_denominator_obstruction.py)

~~~python
from experiments.odd_denominator_obstruction import inverse_prime_shell

print(inverse_prime_shell(32, 12289, 563))  # 1, 64, 21343/12289
print(inverse_prime_shell(32, 7937, 151))   # 1, 128, 1
~~~

**A metric for which the choice of weights matters.** On the same \(p=12289\) ideal take \(\alpha=1+(\zeta+\zeta^{-1})/10\), with an optional common integer scale \(10p^2\). All 64 axes still have energy one before scaling. Every other integral word costs at least \(2(4/5)>1\), and every nonintegral word costs at least \((4/5)(21343/12289)>1\). Thus the same two lines are the only winning children.

At a uniform embedding write \(C=\operatorname{Re}(\sigma\zeta)\), with \(C'\) an independent copy. Then \(\ell=2\operatorname{atanh}(C/5)\). The power sums of the odd \(64\)-th roots give \(\mathbb E C=0,\ \mathbb E C^2=1/2,\ \mathbb E C^4=3/8\). The map \(C\mapsto\ell\) has Lipschitz constant \(5/12\) on \([-1,1]\). Thus
\[
 \mathcal P(xF)\le p^{1/16}\exp\left(\tfrac5{48}\mathbb E|C-C'|\right)
 \le p^{1/16} e^{5/48}<2
\]
by Cauchy–Schwarz. For an exact bound, at \(t=5/48\) the exponential series gives \(e^t\le1+t+t^2/(2(1-t/3))=14809/13344<111/100\), and \(12289\cdot111^{16}<200^{16}\).

The left side of (5) is \(p^{1/16}\exp(\mathbb E\operatorname{atanh}(|C|/5))\). For \(0\le u\le1\), \(u\ge(3u^2-u^4)/2\), since the difference is \(u(1-u)^2(u+2)/2\). Hence \(\mathbb E|C|\ge9/16\), and the test quantity is at least \(p^{1/16}(1+9/80)>2\) by \(12289\cdot89^{16}>160^{16}\). Equation (8) also gives \(g(C_{\rm child})/g(I)\ge p^{1/16}>\sqrt e\). Here (1) covers every winner while (5) and the binary-form determinant condition each miss every winner. The restricted Hermitian weight of either winning child is exactly one, since \((\alpha+\tau\alpha)/2=1\).

The \(12289\) example has ordinary ideal class of order 17. In fact
\[
       u(X)=1-X^4-X^5+X^8+X^9-X^{13}+X^{18}+X^{19}-X^{23}-X^{24}+X^{28}
\]
has \(\operatorname{Res}(X^{32}+1,u)=2371777=12289\cdot193\), with \(u(563)\equiv0\bmod12289\) and \(u(122)\equiv0\bmod193\). Thus \((u(\zeta))=P(193,\zeta-122)\). Since \(122=94^{47}\bmod193\), the other factor is conjugate to \((193,\zeta-94)\) whose order 17 is independently certified. Extend the ideal and metric from degree 32 to \(n=32t\) for any power of two \(t\). Relative trace makes the coefficient blocks orthogonal, hence the \(2n\) signed axes remain the entire shell. Norm back to the base raises the original ideal class to the \(t\)-th power, so its extension retains order 17. At every edge above degree 32 the metric and cofactor of an axis extend from the next lower field, giving \(\mathcal P=1\). Every winning path then reaches the strict degree-32 comparison just proved. [Independent order certificate](TWO_SIDED_NATIVE_GRAPH_EXAMPLE.md#shell-and-ideal-class-certificates)

These separations concern the stated line tests. The finite minima have independent classical coset certificates. At the opposite extreme, the class-counting bound gives \(ND>e^{-O(n)}n^{n/8}\) for every word in almost every canonical unimodular ideal class at this edge. Since (1) is at least \((ND)^{2/n}\), these classes lie outside this theorem's guarantee for large \(n\). [Class bound on every relative quotient](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)
