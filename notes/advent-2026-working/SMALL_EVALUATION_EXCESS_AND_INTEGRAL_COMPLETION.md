# Reference-free integral Gram completion from actual evaluations

Alexander Kolpakov — Advent 2026

**Working manuscript — Chapter \(18.*^{*}\) A polynomial feature map converts an original lattice word into an integer vector in its actual value lattice. We ask for every positive integral Gram matrix whose squared feature values equal a specified polynomial. The prescribed values on a basis consisting of actual evaluations give a finite search budget: the sum of their excess above one. The following proof lists all feasible matrices without a reference metric or a nearby-completion promise. At logarithmic excess the complete acquisition and unit readout have quasipolynomial cost, entirely classically.

The completion problem and shortest-vector coverage are separate. A prescribed polynomial must still give value one to an original minimum in the retained source. For the quadratic and odd-row feature maps, the last section explains exactly how any such small-excess unit is already captured by a small span of known source words. This comparison does not weaken the full matrix-list output, and prevents treating the completion criterion as an unrestricted shortest-vector algorithm.

## 1. Actual evaluation data and statement

Let \(\Gamma\) be an acquired rank-\(P\) actual value lattice of a written tag \(\Phi :S\to Q^{P}\). Work in a specified basis of \(\Gamma\), so its coordinates \(f:S\to \mathbb Z^{P}\) span \(\mathbb Z^{P}\). Supply a specified pure function \(p\) and its complete exact rational linear system

\begin{align*}
 & T(H)=b  \iff   f(x)^{T} H f(x)=p(x) \text{ for } \text{ every } x \in  S. \tag{1}
\end{align*}

The construction of this identity system, source lattice and tag reader is fully charged. No bounded-shell identity or independent product of value spans replaces (1).

Acquire actual source words \(z_{1},\ldots ,z_{P}\) such that

\begin{align*}
 & V=[f(z_{1}) \ldots  f(z_{P})] \text{ belongs } \text{ to } \operatorname{GL}_{P}(Z). \tag{2}
\end{align*}

Their acquisition is part of the interface. In the two explicit whole-source banks it is immediate: the raw quadratic Veronese uses \(e_{i}\) and \(e_{i}+e_{j}\); the odd row bank, with odd integer degree \(h\ge 3\), uses \(e_{i}\) and \(e_{i}\pm e_{j}\). Diagonal subtraction proves these are actual value bases. Thus neither bank needs a shortest-word input for (2).

Put \(d_{i}=p(z_{i})\). If some \(d_{i}\) is not a positive integer, no positive integral completion exists. Otherwise reorder this actual basis so that \(d_{1}=\ldots =d_{r}=1\) and \(d_{r+1},\ldots ,d_{P}\ge 2\). Write \(k=P-r\) and define the numerical evaluation excess

\begin{align*}
 & T_{\mathrm{ex}}=\sum _{j=1}^{k} (d_{r+j}-1). \tag{3}
\end{align*}

There is an exact deterministic classical algorithm listing ALL positive integral solutions of (1), with cost

\begin{align*}
 & (2r+1)^{T_{\mathrm{ex}}} (2T_{\mathrm{ex}}+3)^{k(k-1)/2} \\
 & \times\text{a fixed polynomial in the explicit input size}. \tag{4}
\end{align*}

Every listed matrix has polynomial bit height in the data and \(\log (2+T_{\mathrm{ex}})\), and all false candidates and all outputs are included in (4). In particular \(k\le T_{\mathrm{ex}}\). If \(T_{\mathrm{ex}}=\operatorname{polylog} P\) and the written source/identity system is of quasipolynomial size in the original dimension, this is a quasipolynomial acquisition with a fixed polynomial exponent on original written height. Numerical \(T_{\mathrm{ex}}\) is explicitly charged; a binary-large excess does not meet that corollary.

## 2. Forced unit block and complete integer bounds

Transport a candidate Gram to the actual evaluation basis:

\begin{align*}
 & F=V^{T} H V,    g(x)=V^{-1} f(x).
\end{align*}

Unimodularity of \(V\) makes \(H\) integral exactly when \(F\) is integral, and preserves positivity. The identities are acquired by substituting \(H=V^{-T} F V^{-1}\) into (1). Since \(g(z_{i})=e_{i}\), they force \(F_{ii}=d_{i}\).

In any positive integral lattice, distinct independent unit vectors are orthogonal: their integer inner product has absolute value strictly less than one by strict Cauchy--Schwarz. Hence EVERY positive integral completion has the block form

\begin{align*}
 & F=\begin{bmatrix}I_{r}&B\\B^{T}&C\end{bmatrix},    B \text{ integral }, \\
 & S=C-B^{T} B \text{ positive } \text{ definite } \text{ and } \text{ integral }. \tag{5}
\end{align*}

The equivalence between \(F>0\) and \(S>0\) follows by the exact factorization

\begin{align*}
 & (u,v)^{T} F(u,v)=\Vert u+Bv\Vert _{2}^{2}+v^{T} S v.
\end{align*}

No claim that the off-diagonal block \(B\) vanishes is made. Let \(B_{j}\) be its \(j\)-th column and \(s_{j}=S_{jj}\). The known diagonal identities give

\begin{align*}
 & s_{j}=d_{r+j}-\Vert B_{j}\Vert _{2}^{2}, \\
 & s_{j} \text{ is } \text{ an } \text{ integer } \text{ at } \text{ least } \text{ one }, \\
 & \Vert B_{j}\Vert _{2}^{2}\le d_{r+j}-1. \tag{6}
\end{align*}

For every two different residual indices \(i,j\), positive definiteness of the two-by-two principal minor gives

\begin{align*}
 & |S_{ij}|^{2}<s_{i} s_{j}. \tag{7}
\end{align*}

In particular \(1\le s_{j}\le d_{r+j}\le T_{\mathrm{ex}}+1\) and \(|S_{ij}|\le T_{\mathrm{ex}}+1\). These bounds concern the actual integral Schur complement, so they do not assume a reference or a numerical eigenvalue gap.

## 3. Explicit enumeration and completeness

For each residual column \(j\) enumerate all integer \(B_{j}\) with squared norm at most \(d_{r+j}-1\). One fully elementary implementation lists every sequence of \(d_{r+j}-1\) symbols from \(\{0,+e_{1},-e_{1},\ldots ,+e_{r},-e_{r}\}\), sums the symbols and filters by the squared norm. Every admissible integer vector occurs, because its \(\ell_1\) norm is at most its squared \(\ell_2\) norm, hence at most this sequence length. Zero padding handles shorter sequences. Traverse the fixed-depth symbol tree while maintaining the current vector and squared norm, so each edge has polynomial bit cost; for \(r\ge 1\) its total node count is a constant times its leaf count. Deduplicate using the integer vectors as keys, whose lengths and entry heights are polynomial in \(P\) and \(\log (2+T_{\mathrm{ex}})\). This gives \(O((2r+1)^{d_{r+j}-1})\) trials with polynomial bit work per trial. For \(r=0\) there is exactly one empty column, and no length-\(d\) walk is performed.

Take every combination of the columns and form the \(s_{j}\) by (6). Discard any \(s_{j}<1\). For this choice enumerate the integer off-diagonal entries of the symmetric residual matrix \(S\) in \([-T_{\mathrm{ex}}-1,T_{\mathrm{ex}}+1]\). Its diagonal is already fixed. There are at most \((2T_{\mathrm{ex}}+3)^{k(k-1)/2}\) choices. Test (7) if useful for early rejection, then test \(S>0\) by exact rational elimination. Set \(C=S+B^{T} B\), form \(F\) in (5), and test the ENTIRE transported system (1). Return \(H=V^{-T} F V^{-1}\) only if every test passes. Deduplicate matrices.

Every returned \(H\) is integral, positive and has exactly the prescribed pure values. Conversely any positive integral completion has the forced block (5), satisfies (6), and hence has its \(B\) among the enumerated columns. Its residual \(S\) satisfies (7), so all its off-diagonal entries occur in the search. Its positivity and identity tests succeed. Thus the list is complete, including the assertion that the list is empty when no completion exists. This is stronger than searching a ball about one chosen real completion, but its parameter is (3).

If \(k=0\), there is one possible matrix, \(F=I_{P}\), and the exact identity test either accepts it or proves nonexistence. If \(r=0\), the algorithm simply enumerates all residual integral positive matrices with the known diagonal. Both cases are already counted in (4); no fractional power or empty-basis exception is needed. In general entries of \(B\) have magnitude at most \(\sqrt{T_{\mathrm{ex}}}\), entries of \(S\) at most \(T_{\mathrm{ex}}+1\), and entries of \(B^{T} B\) are bounded by \(T_{\mathrm{ex}}\). Integer matrix transport through the acquired \(V\) and \(V^{-1}\) therefore preserves polynomial bit height.

## 4. What this preserves for an original-word reader

Suppose a nonzero original minimum \(x_{*}\) belongs to \(S\) and \(p(x_{*})=1\). If at least one positive integral completion exists, the complete search returns one; its actual tag \(f(x_{*})\) is an integral unit. In this measured regime ALL unit enumeration is classical as well. The integral unimodular change \((u,v)\to (u+Bv,v)\) identifies \(F\) with \(I_{r}\) direct-sum \(S\). Its complete unit list is therefore \((u,v)=(\pm e_{i},0)\), together with \((-Bv,v)\) for every \(S\)-unit \(v\). There are at most \(2r+2k=2P\) such vectors: in any positive integral lattice, distinct unit directions are orthogonal.

For completeness, enumerate the \(S\)-units without a quantum subroutine. In \(a 3/4-LLL\) basis of the rank-\(k\) integral Gram \(S\), the first vector has squared norm at least one and consecutive Gram--Schmidt squared lengths decrease by at most a factor two. Hence every Gram--Schmidt length is at least \(2^{-(k-1)/2}\). Reverse triangular enumeration in the closed radius-one ball has at most \((k+1)(1+2^{(k+1)/2})^{k}=2^{O(k^{2})}\) nodes. Exact rational squared comparisons include all boundaries, and filtering norm exactly one discards zero. Standard polynomial-bit LLL and integer interval bounds retain polynomial original height. For \(k=0\) this list is empty. Transform by \(V\) to the original actual feature basis and invoke the supplied complete original-word reader, verifying each result in the original source and metric. The total cost is (4) times \(2^{O(k^{2})}\) and the written reader cost; for \(T_{\mathrm{ex}}=\operatorname{polylog} P\) it remains QP with a fixed original-height exponent. The search and unit enumeration are deterministic and have no useful-branch probability or advice failure.

For the two stated banks the readers are themselves classical. A full quadratic tag determines an original vector up to global sign: reject if all square coordinates vanish or a chosen nonzero one is negative; otherwise test its integer square root, recover every other coordinate from the mixed products, and check all entries and original membership. For a nonzero odd-row tag, a nonzero row determines the primitive integer original direction; test its entire tag against the submitted unit, then compare the two signs in the original metric. Primitive unit norm excludes nontrivial integer scaling. Numerical row degree and power-output heights remain charged as in the earlier reader. Thus this entire completion-and-readout composition is classical for these banks.

The known unit evaluations \(z_{1},\ldots ,z_{r}\) need NOT include an original minimum. In (5), a unit with residual coordinate \(v\ne 0\) satisfies \(v^{T} S v=1\) and \(u=-Bv\). Such a word may be unknown when the metric is acquired, and the original reader handles it after unit listing. Thus the proof does not discard unknown unit directions by imposing a residual eigenvalue greater than one. Alternatively a unit may have \(v=0\) and \(u\) a signed coordinate vector. The construction retains both possibilities.

The condition \(p(x_{*})=1\) and retention of \(x_{*}\) in \(S\) remain separate source claims. This note does not derive those claims for arbitrary original Grams. Its guarantee is unconditional for the specified completion problem once the actual data (1)--(3) have been acquired: every feasible positive integral completion is found at the explicit price (4).

## 5. Comparison with rounding and a complete small example

Global spectral slack is unsuitable for the unit problem in an actual integral basis. If \(p(x)=1\) and \(f(x)\ne 0\), every real completion \(H\) satisfies \(1=f(x)^{T} Hf(x)\), so it cannot obey \(H>I\). In a nonzero integer correction lattice, the ceiling of any positive coordinate-rounding bound is at least one. Therefore a sufficient condition requiring \(H>RI\) with \(R\ge 1\) cannot cover a unit-protecting \(p\). Anisotropic rounding might still be useful, but its relative error must be proved rather than inferred from a small geometric cap.

Even an already positive reference does not make nearest integer correction safe. For \(f=(x^{2},xy,y^{2})\),

\begin{align*}
 & H(t)=\begin{bmatrix}1&-1&t\\-1&3-2t&-1\\t&-1&1\end{bmatrix}, \\
 & p=(x^{2}-xy+y^{2})^{2},
\end{align*}

the full integer family has \(t \in  Z\) and is positive exactly for \(-1/2<t<1\). Its kernel Frobenius Gram is [6]. Thus \(H(9/10)\) is positive but its unique nearest integer correction \(H(1)\) is singular, while \(H(0)\) is integral positive. In contrast, the actual evaluation basis at \(e_{1},e_{2},e_{1}+e_{2}\) has all three pure values equal to one. Our excess is \(T_{\mathrm{ex}}=0\), so \(F=I_{3}\) is forced and transport gives \(H(0)\) immediately, without a reference or a search radius. This is a calibration of the new complete acquisition criterion, not a claim of a previously hard shortest-vector instance.

For the full quadratic or odd-row bank the words in (2) are explicit, so (3) is an input-computed test on any written \(p\). Their products and identities remain sparse at the previously charged size. The unit-block transformation may destroy the earlier support orthogonality, but the present proof does not use that orthogonality or silently substitute its Frobenius scale: it uses exact positive-integral block algebra and complete enumeration.

The general actual correction and readout interface is developed in [Chapter 14](INTEGRAL_GRAM_COMPLETION_AND_ORIGINAL_READOUT.md). The exact odd-row parity basis is proved in the [odd-row value-lattice source](../research-audits/global-unconditional-audit-2026-12-06/LARGE_ODD_ROW_TAGS_EXACT_PARITY_VALUES_AND_INTEGRAL_PRODUCT_METRICS.md). [Chapter 15](CLASSICAL_GRAM_CORRECTION_LISTS.md) gives the complementary classical support-block method for correction balls about a prescribed reference. The reference-free small-excess bounds (5)--(7), exhaustive acquisition (4) and classical residual-unit enumeration are proved above. Standard polynomial-bit integer linear algebra and LLL are the only lattice algorithmic foundations needed here; no quantum stage, general exact CVP oracle or integer semidefinite oracle is imported.

## 6. Sharper Schur enumeration and the logarithmic-excess bound

The uniform off-diagonal interval in Section3 can be replaced by its exact necessary interval from (7). For a fixed cross block \(B\) and resulting positive integers \(s_{i}\), enumerate each \(S_{ij}\) over the integers \(n\) satisfying \(n^{2}<s_{i} s_{j}\). Its endpoints are computed by an exact integer square root of \(s_{i} s_{j}-1\). No floating-point boundary decision is used. This only removes candidates that cannot be positive; the completeness proof is unchanged.

Write \(T=T_{\mathrm{ex}}\). The number of choices for a pair \(i<j\) is at most \(2 \sqrt{s_{i} s_{j}}+1\le 3 \sqrt{s_{i} s_{j}}\). Moreover

\begin{align*}
 & \sum _{i} s_{i}=k+T-\sum _{j} \Vert B_{j}\Vert ^{2}\le k+T.
\end{align*}

For \(k\ge 1\), the arithmetic--geometric mean inequality therefore gives the following bound on all residual off-diagonal choices:

\begin{align*}
 & \prod _{i<j} 3 \sqrt{s_{i} s_{j}} \\
 & =3^{k(k-1)/2} (\prod _{i} s_{i})^{(k-1)/2} \\
 & \le 3^{k(k-1)/2} (1+T/k)^{k(k-1)/2} \\
 & \le \exp (O(k^{2}+kT))\le \exp (O(T^{2})). \tag{8}
\end{align*}

The middle inequality uses \(\log (1+T/k)\le T/k\). It includes \(k=1\), when every product is empty and there are no off-diagonal choices. For \(k=0\) the direct forced identity matrix is already handled. Each integer interval contains zero, so the number of nodes in the sequential off-diagonal enumeration is at most a polynomial factor times its number of leaves. Thus no larger hidden prefix search occurs.

Combining the unchanged cross-column search with (8) strengthens the complete matrix-list bound to

\begin{align*}
 & (2r+1)^{T} \exp (O(T^{2})) \\
 & \times\text{a fixed polynomial in the explicit input size}. \tag{9}
\end{align*}

The residual classical unit enumeration costs \(2^{O(k^{2})}\) and is absorbed into (9). In particular, for \(T=O(\log (2P))\), the entire completion-and-unit-list stage costs \(\exp (O(\log ^{2}(2P)))\) times a fixed polynomial in the explicit input size and written reader cost. This sharper conclusion removes the extra log \(T\) in the earlier coarse bound; all source-acquisition and original-reader costs remain explicitly charged. If these data themselves have a larger size as functions of the original dimension, that size is still paid and is not replaced by \(P\) alone.

The sharper count uses the same actual evaluation data and identity system. It changes neither the hypotheses nor the original-word retention scope.

## 7. A small original-section reader for the two explicit banks

There is a useful independent interpretation of the original-word coverage in Section4. Keep the actual evaluation basis (2), and suppose some positive integral completion makes an original tag a unit. If its coordinates in that basis are \((u,v)\), the orthogonal splitting (5) gives exactly two possibilities. Either \(v=0\) and \(u\) is a signed coordinate vector, or \(v\) is an \(S\)-unit and \(u=-Bv\). In the latter case \(v\) has at most \(k\) nonzero coordinates. The union of the nonzero row supports of \(B\) has size at most the number of its nonzero integer entries, which is at most \(\sum _{j} \Vert B_{j}\Vert ^{2}\le T\). Hence \((u,v)\) has support at most \(k+T\le 2T\). Every unit tag is therefore a linear combination of at most \(\max (1,2T)\) of the ACTUAL evaluation columns \(f(z_{i})\). This bound uses no assumed sparsity of the unknown original word.

For the full quadratic bank, transform that feature equality back to its raw symmetric-matrix interpretation. It says

\begin{align*}
 & x x^{T}=\sum _{i \in  I} \alpha _{i} z_{i} z_{i}^{T}, \\
 & |I|\le \max (1,2T).
\end{align*}

The column space of the right side lies in \(\operatorname{span}_{Q}\{z_{i}:i \in  I\}\); since \(x\) is nonzero, the column space of \(x x^{T}\) is Qx. Thus \(x\) belongs to that known-word span. For the odd-row bank, the analogous raw equality is

\begin{align*}
 & a_{h}(x) x^{T}=\sum _{i \in  I} \alpha _{i} a_{h}(z_{i}) z_{i}^{T}, \\
 & a_{h}(z)=(z_{j}^{h-1})_{j}.
\end{align*}

Here \(a_{h}(x)\) is nonzero, so the row space of the left side is Qx and is contained in the same known-word span. These arguments remain valid after any acquired actual feature-basis change, because that change is inverted before taking matrix row or column spaces. They do not claim this property for an arbitrary tag dictionary.

Consequently one can enumerate all subsets \(I\) of the \(P\) supplied source words of size at most \(s=\min (P,\max (1,2T))\), acquire the ORIGINAL lattice section

\begin{align*}
 & L_{I}=L \cap  \operatorname{span}_{Q}\{z_{i}:i \in  I\},
\end{align*}

and solve exact SVP in each nonzero section using the original positive metric. Rational elimination followed by integer normal forms computes the actual section, not the sublattice merely generated by the listed words. Its rank is at most \(s\), and its basis and restricted Gram have polynomial bit height in the written original data and the actual evaluation words. Every returned vector belongs to \(L\). If any original first has a unit tag under any feasible completion, one enumerated section contains that first, so the shortest original vector returned across ALL sections is a true original first. No metric completion or successful subset need be supplied in order to run this section bank.

There are at most \((P+1)^{s}\) subsets. The standard deterministic rank-\(s\) exact SVP algorithm has cost \(2^{O(s)}\) times a fixed polynomial in the written basis/Gram height. Thus this alternative original-word search costs \((P+1)^{O(T+1)} 2^{O(T)}\) times a fixed polynomial in the original and evaluation-word bit size. The exact SVP interface is the imported Micciancio--Voulgaris Theorem 3.1/Corollary 3.2; its explicit extension to arbitrary input bit size is stated immediately before Section3 ([primary paper](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf)). Its internal Voronoi algorithm is not reproved here. There is also a complete elementary alternative sufficient for the logarithmic-excess conclusion. Apply \(3/4-LLL\) to a rank-\(s\) section basis and let \(R=\Vert b_{1}\Vert\) in its original positive metric. The Gram--Schmidt inequalities give \(\Vert b_{i}^{*}\Vert ^{2}\ge R^{2} 2^{-(i-1)}\). Some shortest nonzero vector has norm at most \(R\). Enumerate the ball of radius \(R\) by reverse triangular coordinates; at each level the allowed integer interval has length at most \(2R/\Vert b_{i}^{*}\Vert \le 2^{(s+1)/2}\). Thus there are at most \((s+1)(1+2^{(s+1)/2})^{s}=2^{O(s^{2})}\) nodes. All interval and norm comparisons are exact rational squared comparisons. Discard zero and return the least original squared norm among the enumerated vectors; the list contains \(b_{1}\) and an actual shortest vector. Polynomial-bit LLL bounds and the triangular coordinate bounds keep all work heights polynomial in the written input and \(s\). This gives an internal \(2^{O(s^2)}\) SVP proof, and still yields \(\exp (O(\log ^{2}(2P)))\) when \(T=O(\log (2P))\); it needs no imported Voronoi algorithm.

The section bank also gives a safe candidate when its retention hypotheses fail, but that candidate is not thereby certified globally shortest. This corollary shows that, for these two banks, the small-excess unit-protection regime is already covered by a paid small known-word-span search. It does not give a universal sparse-span theorem or remove the need to retain an original first. The complete listing of ALL positive integral completions in Sections1--6 is a separate stronger output, and does not follow merely from solving those original sections. The actual-value support, row and column spaces, and original-section arguments above give the complete coverage comparison.
