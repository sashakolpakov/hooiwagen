# Relative ratio centers and exact original-minimum readout

Alexander Kolpakov — Advent 2026

Research note, 10 December 2026.

For every weighted unary dyadic ideal lattice, a relative \(1/(4n)\) approximation to the Galois ratio of one actual shortest word gives an exact shortest word by one rank-two canonical filtration and a small-field section solve. The reader is given only the approximate center, not the word, its ratio, its grade, or its ideal cofactor. Its filtration cutoff is the input-known rational number \(1/(4n)\). For the automorphism \(\sigma:\zeta\mapsto\zeta^5\), the final section has rational dimension two.

This is a conditional approximation-to-word theorem. It does not construct such a center on an arbitrary input. Every false center has a bounded cost and either supplies an original lattice word or is rejected. The exact coefficient ideals, the native rank, the original metric, and the bit lengths are included below.

## 1. Input and promise

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge4\) dyadic. The unary input is a fractional \(R\)-ideal \(I\), a totally positive \(\alpha\in K^+\), and the physical squared norm
\[
 q_\alpha(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x).
\]
All arithmetic and the output word use this original norm. Put
\[
 g=(NI)^{2/n}(N\alpha)^{1/n},
 \qquad
 \mu=\min_{0\ne x\in I}q_\alpha(x).                              \tag{1}
\]
Thus \(g\) is the squared normalized determinant of the actual ordinary lattice. Minkowski gives \(\mu\le ng\).

Fix a written field automorphism \(\sigma\), and put \(F=\operatorname{Fix}\sigma\), \(m=[F:\mathbb Q]\). For \(\sigma\zeta=\zeta^5\), one has \(F=\mathbb Q(i)\) and \(m=2\). Set
\[
                         \eta=\frac1{4n}.                       \tag{2}
\]
The reader receives \(T\in K\). Its success promise is that some actual nonzero shortest word \(x\in I\) has
\[
 c=\frac{x}{\sigma x},
 \qquad
 \left|\frac{\nu T}{\nu c}-1\right|\le\eta
 \quad\text{at every complex embedding }\nu.                    \tag{3}
\]
The algorithm does not receive \(x,c,\mu\), or a certificate of (3). Conjugate embeddings give the same absolute inequality, so one representative of each pair suffices.

In general \(N_{K/\mathbb Q}c=1\), but \(|\nu c|\) need not equal one. The metric below is designed for relative errors and does not assume a balanced ratio or a canonical unitary input.

## 2. The unknown first-word cofactor has a universal normalized bound

For the promised word define the integral ideal
\[
                      C=(x)I^{-1}\subseteq R.
\]
AM–GM in the physical metric gives
\[
 q_\alpha(x)\ge (N\alpha)^{1/n}|Nx|^{2/n}
              =g\,(NC)^{2/n}.
\]
Consequently
\[
              NC\le(\mu/g)^{n/2}\le n^{n/2}.                    \tag{4}
\]
This is a bound on a word-dependent integral ideal, not a bound on the written numerator or denominator of \(I\).

The input-computable ideal
\[
                         B=I/(\sigma I)
\]
has norm one. Introduce only for the proof
\[
 A=(c)B^{-1}=C/(\sigma C)
                    =\mathfrak a/\mathfrak b
\]
in reduced form. Its two integral coprime parts have the same norm,
\[
          N\mathfrak a=N\mathfrak b=:N_0,\qquad
          \mathfrak a\mid C,\qquad
          N_0\le NC\le n^{n/2}.                                \tag{5}
\]
The valuation assertion is \(\max(v(C)-v(\sigma C),0)\le v(C)\). Neither \(A\) nor its parts need be unitary. Nothing below asks the algorithm to compute these unknown ideals.

## 3. An actual rank-two coefficient lattice

Form from the input
\[
                       M=R\oplus B^{-1}.                       \tag{6}
\]
It is a full \(R\)-module of native rank two, possibly nonfree. Its element \((f_0,f_1)\) denotes \(f_0+f_1X\). The associated homogeneous form
\[
                     f_0\,\sigma z+f_1z
\]
sends every \(z\in I\) into \(\sigma I\). Thus (6) is an actual coefficient-ideal module. It is not being substituted for the possibly larger full module of all integer-valued forms.

Evaluation at the unknown \(c\) has exact image
\[
 E=R+(c)B^{-1}=R+A=\mathfrak b^{-1},
 \qquad g(E)=N_0^{-2/n}\ge\frac1n                              \tag{7}
\]
in the canonical normalized-trace metric. Its exact kernel lattice is
\[
        M\cap K(-1,c^{-1})
                   =\mathfrak a(-1,c^{-1}).                    \tag{8}
\]
Indeed the first coordinate parameter must lie in \(R\cap A=\mathfrak a\). These two exact ideals account for all coefficient denominators. No freeness or global ideal generator is assumed.

Reject \(T=0\). For \(T\ne0\) give (6) the rational invariant positive metric whose local form is
\[
 H_{\nu,T}(f_0,f_1)
     =|f_0+Tf_1|^2+\eta^2|T|^2|f_1|^2.                         \tag{9}
\]
The squared norm is the normalized trace of these local forms. Since a nonzero field element has no zero embedding, (9) is positive definite. Its Gram, scalar mark, ideal basis, and rational entries are computable exactly from \(I,T\), and \(n\). The original physical metric \(\alpha\) is not silently replaced: (9) is an auxiliary coefficient metric, and the final word is optimized in \(q_\alpha\).

## 4. A known cutoff separates the true kernel from evaluation

In the coordinates \((f_0+Tf_1,\eta Tf_1)\), evaluation at \(c\) is the row
\[
                      \left(1,\frac{c-T}{\eta T}\right).
\]
Under (3) its local squared operator norm is at most
\[
 1+\frac{|T/c-1|^2}{\eta^2|T/c|^2}
       \le 1+\frac1{(1-\eta)^2}<3.                             \tag{10}
\]
Thus evaluation into \(E\) equipped with one third of its usual metric is a contraction. By (7), this target ideal has squared scale at least \(1/(3n)\).

For a vector \(a(-1,c^{-1})\) in (8), its local coefficient norm is
\[
 |a|^2\left(\left|\frac{T}{c}-1\right|^2+
                      \eta^2\left|\frac{T}{c}\right|^2\right).
\]
In normalized-trace coordinates the squared normalized determinant of an ideal line is its ideal scale times the geometric mean of this local factor. Therefore (5) and (3) imply that the kernel lattice has scale at most
\[
 N_0^{2/n}\eta^2[1+(1+\eta)^2]
                   \le 3n\eta^2=\frac3{16n}.                  \tag{11}
\]
Saturation in \(M\) can only decrease that scale.

Compute the largest canonical filtration prefix of \((M,H_T)\) with squared slopes at most
\[
                         b=\frac1{4n}.                        \tag{12}
\]
The inequalities
\[
                 \frac3{16n}<\frac1{4n}<\frac1{3n}              \tag{13}
\]
show two things. First, the prefix is nonzero because a nonzero line of scale below \(b\) exists by (11). Second, its evaluation at \(c\) is zero: the filtration evaluation lemma forbids a nonzero contraction from a prefix with slopes at most \(b\) into the rank-one target of scale at least \(1/(3n)\). Equivalently apply that lemma to the rescaled target in (10). Hence the acquired prefix has field dimension exactly one and is the line of the exact polynomial
\[
                              X-c.                            \tag{14}
\]

The field \(K\) is used in the native filtration, so this call has rank two rather than ordinary rank \(2n\). The unknown \(c,N_0,\mu\), and the cofactor \(C\) occur only in the proof. The module, the positive metric, and the threshold actually supplied to the filtration are (6), (9), and (12).

This proof uses the actual first-word inequality (4). It does not assert a polynomial identity on an unbounded source branch or a local quadric. Nor does a general relative approximation to an arbitrary long word satisfy the same cofactor bound.

## 5. Complete handling of a trial and its original-word reader

For each supplied center use the following finite procedure.

1. Reject \(T=0\); otherwise form (6) and (9), and compute the prefix (12).
2. If its field dimension is not one, reject this trial. In dimension one choose a nonzero row \((f_0,f_1)\). Reject \(f_1=0\), or the root \(c'=-f_0/f_1=0\).
3. Solve exactly over \(\mathbb Q\)
   \[
                            \sigma z=(c')^{-1}z.                \tag{15}
   \]
   Reject a zero solution space. A nonzero solution space is an \(F\)-line: dividing any two nonzero solutions gives a \(\sigma\)-fixed ratio. It therefore has ordinary dimension exactly \(m\).
4. Intersect that rational space with the original ideal \(I\) by HNF. Solve exact nonzero SVP on the resulting rank-\(m\) lattice in the original Gram \(q_\alpha\). Return that valid original word and its exact grade.

For any correct center the proof forces \(c'=c\); the section in (15) contains an original first. Its exact section minimum is consequently the global minimum. Every incorrect center is either rejected or produces an actual nonzero original word. Thus the least grade returned by a finite bank is exactly \(\mu\) whenever the bank contains one center satisfying (3). No promise verifier is required, and no false trial is allowed to supply an unverified grade or a nonmember.

For \(\sigma\zeta=\zeta^5\), the final section is Gaussian and has ordinary dimension two. More generally the exact section solve costs \(2^{O(m)}\operatorname{poly}(\beta)\). The theorem supplies a shortest word, not automatically every global tie: a single center need cover only one first. If every relevant ratio is covered, the corresponding complete section lists can also be read and deduplicated, with their output charged.

## 6. Height and full cost

Let \(\beta_{\rm in}\) include the written unary chart and original rational Gram, and let \(\beta_T\) be the supplied center's length. Ideal arithmetic on (6), construction of (9), the native mark, and the exact rational kernel and intersection computations have bit lengths polynomial in \(n,\beta_{\rm in},\beta_T\). No numerical prime, cofactor norm, or grade interval is scanned. The two-column canonical-filtration cost is
\[
          2^{O(\log^2 n)}
                   \operatorname{poly}(\beta_{\rm in}+\beta_T).
                                                               \tag{16}
\]
This uses the established fixed-native-rank filtration algorithm, not an ordinary dimension-\(2n\) exact SVP call. Its recognized failures may be retried with their expected cost; a bounded retry policy instead returns a declared failure. No useful-branch amplitude or postselection is assumed.

Including (15), a trial costs (16) plus \(2^{O(m)}\operatorname{poly}(\beta_{\rm in}+\beta_T)\), with a fixed polynomial exponent in original heights. A bank of \(2^{O(\log^2 n)}\) centers of polynomial written height therefore has strict quasipolynomial total cost when \(m=O(\log^2 n)\); in particular this holds for \(\sigma=5\).

The promise uses \(O(\log n)\) bits of relative precision. A polynomial original-bit absolute mesh suffices to represent a successful center; it is not generally an \(O(\log n)\)-bit absolute mesh. To see this without knowing the first, let \(G\) be the original positive rational Gram in its written integer basis. Any basis vector supplies an input-computable upper bound \(U\) on \(\mu\). An explicit eigenvalue lower bound, for example from \(\det G\) and \(\operatorname{tr}G\), gives
\[
       \|v\|^2\le U/\lambda_{\min}(G)
                 \le 2^{\operatorname{poly}(n,\beta_{\rm in})}
\]
for the integer coordinates of every first word. Applying the written field chart, \(\sigma\), and exact field inversion shows that \(c=x/\sigma x\) has polynomial bit height. Inversion is rational linear algebra on the multiplication matrix, so its cost and output bounds are polynomial.

The same bounds give an input-computable \(L=\operatorname{poly}(n,\beta_{\rm in})\) such that all these possible ratios obey
\[
                        2^{-L}\le|\nu c|\le2^L.
\]
For example first bound all power-basis coefficients and all embeddings from above, and use \(Nc=1\) for a corresponding lower bound. Rounding each exact power-basis coefficient of such a \(c\) to error at most \(\eta 2^{-L}/n\) gives absolute embedding error at most \(\eta2^{-L}\), hence (3). The needed accuracy is \(L+O(\log n)\) bits per coefficient. This proves an input-height bound on possible successful centers; it is not an algorithm for locating their unknown coefficients or enumerating the entire mesh.

## 7. Scope and sources

The center reader has no prescribed first, exact ratio, unknown ideal norm, or numerical grade input. Its only extra datum is \(T\), with the existence promise (3) for at least one member of a bank. A general algorithm producing a hitting bank from the original Gram is not proved here.

The acquired two-window family in the [companion on nonintegral phase patches](NONINTEGRAL_PHASE_PATCHES_ON_ACQUIRED_FIRST_SHELLS.md) supplies one concrete source-only phase bank through its existing verified model transport. There the approximate-metric mechanism is a new composition of already priced operations; the family solver and its coverage are inherited. This universal note does not inherit that model restriction in its reader, but it also does not extend the model's acquisition to all inputs.

The native filtration evaluation lemma is the one used in the [trace-bound audit](../../TRACE_BOUND_EXACT_SVP.md); its whole-prefix form is also proved in the [complete-prefix reader](COMPLETE_CANONICAL_PREFIXES_AND_FINITE_POLYNOMIAL_READOUT.md), first published at checkpoint 23779b6. The product-height normalization is that of [tensor sections from local patch widths](https://github.com/sashakolpakov/hooiwagen/blob/426aa14ccdfdc2300488c40e24244f8e6e0aa6da/research-audits/dyadic-single-row/TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md) (SHA-256 `325b3b0edab93aae9cea4983901658d5a883bbab56afdfa0aaeda32497775431`).

The certified filtration foundation is [primary Corollary 9.9 and the definition of zero error in Definition 9.8](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=46), pinned at formal-math commit `487d55985d80f85f6b749248c513ec43eae38336`. The readable extraction used for static review has SHA-256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`; the operative passage is printed page 46. This invocation uses its established quantum sampler/filtration construction. Each bounded execution returns a correct certified filtration or recognized failure, with failure probability at most one half; retries have the stated expected cost.

The exact coefficient-ideal calculation extends the final section of [translated phase equations on actual first shells](https://github.com/sashakolpakov/hooiwagen/blob/426aa14ccdfdc2300488c40e24244f8e6e0aa6da/research-audits/dyadic-single-row/TRANSLATED_PHASE_EQUATIONS_ON_ACTUAL_FIRST_SHELLS.md) (SHA-256 `8db0f4406150047aff749bbefd66a3a8d24f9eb8f238c2ae92d3607d5deb5641`). The weighted first-word cofactor bound and the relative center metric were developed in the accompanying root and independent-review exchange.

The proof was developed and reviewed analytically and statically. No mathematical program, numerical experiment, test, or build was run. The publication copy changes only metadata and source links from the fully reviewed draft, SHA-256 `a9b6049b8ca0cfafabe082881da58bb5726817960f0cc5ee3524d05fb6c9396e`.
