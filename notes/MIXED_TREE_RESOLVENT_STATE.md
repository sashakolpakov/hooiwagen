# Preparing one native state from different tensor trees

On the full physical digit box, give excluded strings filter value zero, so all row/column concatenations have defined labels. Let \(g=1-K\) vanish exactly on the native guarded words, with \(\gamma\le g\le1\) elsewhere for a known \(\gamma>0\). Let \(M\) bound the total number of strings. A known path-dependent scale \(t\) may be used if it is strictly positive on the entire box. Set \(s(x)=g(x)/t(x)\), and require \(\gamma\le s\le H\) on foreign words for known bounds. In the unscaled case \(t=1,s=g,H=1\). Assume \(g,t\) can be constructed as rational tensors on the permissible trees; no tensor for their quotient is required. On a positive shift \(z\) seek the tensor
\[
                  W_z(x)=\frac{1}{s(x)+z}
                         =\frac{t(x)}{g(x)+zt(x)} .
\]
Values on specified strings are available immediately. Equivalence of a proposed tensor \(C\) is tested by summing \(((g+zt)C-t)^2\) on the physical strings. Thus the counterexample learner and the search across a family of allowed coordinate splits apply. [Acquiring the tree and its tensor](HIDDEN_TREE_NATIVE_INVERSE.md)

### Product suppression by separate linear contractions

Suppose the learner obtains tensors for \(k\) **distinct** positive shifts \(z_j\), each on its own tree. Define
\[
 P(s)=\prod_{j=1}^k \frac{z_j}{s+z_j}
     =\sum_{j=1}^k\frac{c_j}{s+z_j},\qquad
 c_j=\frac{\prod_l z_l}{\prod_{l\ne j}(z_l-z_j)} .
\]
The identity follows by clearing denominators and evaluating at each \(-z_j\). The pointwise product is one on native words and is in \([0,\rho]\) on all foreign words, with \(\rho=\prod_j z_j/(\gamma+z_j)\). For each physical prefix \(\pi\), compute \(T_\pi=\sum_{x\succeq\pi}P(s(x))\) as the displayed **linear combination** of \(k\) contractions. Each term is contracted on its own tree with the same physical digits pinned. No joint tensor layout is required. When \(M\rho\le1/8\), absolute arithmetic error below \(1/8\) permits exact rounding at every prefix. This gives exact empty answers, exact counts, and the uniform native state at the first occupied grade. For example \(O(\log(2M))\) different shifts in \([1,2]\) suffice at fixed \(\gamma>0\); none has to approximate the native indicator on its own.

The shifts can be arbitrarily large when \(s\le H\). Use
\[
             \widehat P(s)=(1-s/H)^k P(s).
\]
Its only possible poles are the same simple poles. Its numerator and denominator have equal degree, so its partial fraction expansion has one additional constant, priced by the number of strings with the pinned digits. It stays one at zero, and throughout the foreign range \(0\le\widehat P(s)\le(1-\gamma/H)^k\). Thus for the native filter with \(\gamma=3/4,H=1\), **any** \(k\ge\lceil\log_4(8M)\rceil\) distinct positive shifts whose tensors can be acquired suffice. Tiny shifts can still require fewer tensors via the first bound. If the positive score alphabet consists of \(d\) known values \(a_i\), the numerator factor can instead be \(\prod_{i=1}^d(1-s/a_i)\) whenever \(d\le k\). The resulting partial fraction sum is the exact indicator on this alphabet. For an equally weighted bank of finitely many Boolean checks the entire possible score alphabet is supplied by the bank size.

There is also a measured bound. Compute \(R_\pi=\sum_{x\succeq\pi}s(x)P(s(x))\) from the same separate contractions, because \(s/(s+z_j)=1-z_j/(s+z_j)\). The count \(N_\pi\) lies in
\[
                 T_\pi-R_\pi/\gamma\ \le N_\pi\le\
                 T_\pi-R_\pi/H .
\]
The widths add over children. With rational shifts, exact arithmetic gives an integer whenever the interval contains just one. At each depth at most \((1/\gamma-1/H)R_{\emptyset}\) prefixes can contain two or more. Split those prefixes and original-test any remaining leaves. For algebraic shifts use outward interval arithmetic, adding at most \(1/4\) to each width; each unresolved prefix then has true width at least \(3/4\). Quasipolynomial measured total width suffices even if the worst-case bound \(M\rho\) is large.

### Discovering the shifts before choosing any tree

At fixed rank cap \(r\) run the tree search first over the rational function field \(\mathbb Q(Z)\). All label queries are literal functions \(t(x)/(g(x)+Zt(x))\). The field is formally real, so a sum of squares of rational functions vanishes identically only if every summand does. Alternatively, zero of a written weighted tree function is tested by spanning the reachable vectors bottom-up with actual subword representatives. A root vector with nonzero output gives an actual counterexample.

If a tree succeeds generically, its identities hold at every positive rational specialization away from the poles of the constructed cores. Choose \(0<z\le\gamma/(16M)\) avoiding those finitely many poles by scanning a grid of more points than their summed degrees. Then \(M z/(\gamma+z)<1/8\). This prices a successful state before a native word is known.

If all generic trees are rejected, the search has stored at most one nonzero minor on each rejected set. Each entry of such a minor on literal row and column strings is \(1/(Z+s(x))\). Clearing the denominators in an \((r+1)\)-square minor gives a nonzero integer numerator of degree at most \((r+1)^2\) after clearing constant denominators. For any positive \(z\) admitting any rank-\(r\) tree, that tree contains a generically rejected set; the stored minor on that set must vanish at \(z\). Its denominators are strictly positive there. Consequently **all** possible successful positive shifts are among the positive real roots of this finite input-computed list. Isolate and deduplicate the roots, then test each with the same tree learner over its real algebraic number field. Every successful root may use a different tree. Use all successful shifts for the product test, which only improves its pointwise upper bound. If none succeeds, the minors and specializations certify this for the tree family and rank cap.

For bit complexity, during the generic learner every table entry is a known rational function with linear denominator. Transition coefficients are ratios of minors with degrees and coefficient bit lengths polynomial in \(r\) and the label bit lengths. They are recomputed from literal labels on each update. The constant-order equivalence contraction uses a polynomial number of cores per term. Clearing the product of their written denominators with the required fixed multiplicities bounds its total degree and coefficient bit length polynomially in the tree and learner resources (the logarithm of the number of expanded terms is polynomial as well). Thus the symbolic computation and univariate root isolation are within polynomial cost in those resources. The algebraic searches use one root field at a time. For the final linear mixtures, different roots need no common number field: standard separation bounds applied to the integer product of the distinct squarefree defining polynomials bound the negative logarithms of all nonzero pairwise distances polynomially in the written list. Absolute root sizes obey the usual coefficient bound. These bounds control \(\log^+ |c_j|\) and the precision needed for their finite products and divisions. Compute each single-tree sum in its own root field, then combine certified real intervals. A margin such as \(M\rho\le1/8\) can be used with an acceptance test at \(1/4\), avoiding an exact sign decision in a compositum at equality. Precision in the measured count intervals is likewise fixed afresh per prefix. The costs include unsuccessful trees, shifts and prefixes.

The scale allows arithmetic beyond a function of a single raw syndrome. For example, with nonnegative additive readings \(A,B\) and \(AB>0\), take \(g=(A-B)^2,\ t=4AB\). At shift one, \(t/(g+t)=4AB/(A+B)^2\). On a window with a relative gap \(|A-B|\ge\eta(A+B)\) on unequal words, powers suppress all of them, and a Laplace expansion of the positive additive denominator prices these powers on one physical graph even when its exact matrix rank is large. The zero factors may be handled separately. This example uses the direct attenuation bound and needs no global upper bound on \(g/t\). [Relative-gap proof and cost](ADDITIVE_RESOLVENT_TENSOR_PRICE.md)

The theorem gives a quasipolynomial search and exact preparation if the input supplies a suitably priced family of splits with enough compressible shifts or sufficiently small measured width. The construction finds the shifts themselves. It leaves open whether unrestricted tower windows always supply such a family, or yield an affordable preserving cut when all shift tests fail.
