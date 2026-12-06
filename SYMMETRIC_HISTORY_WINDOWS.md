# Tensor powers of window readings on the same physical word

Fix a finite ambient grade \(X\), for example all physical integer words of squared coefficient energy \(B>0\). Write \(M\ge\max(1,|X|)\) for an explicit upper bound. The native set \(A\) at this grade consists of words satisfying \(\sigma(f)=0\) in \(\mathbb F_p\). Its size and its words are unknown. The original energy and syndrome are computable on a completed word. We give an input algorithm for finding and testing **unknown windows** that use a few of the available readings.

Choose \(d\) real readings \(x_j(f)\in[0,1]\). For the balanced-split tower take the real or imaginary part of a normalized joint Fourier moment over the histories of the **same** word \(f\), rescaled to \([0,1]\). A pattern may read every internal vertex. Its complex moment has the form
\[
     \phi_j(f)=b_j\prod_i L_{ij}(f_i),\qquad |b_j|,\ |L_{ij}(a)|\le1 .
\]
The coordinate factors come from the two-child recursion on one digit, divided by its unweighted count. The interval factors are in \(b_j\). Use the ordinary physical counting measure at the root. Constraints defining \(X\) must have a priced additive transfer, also under digit pins. A zero local unweighted count excludes that digit. [Full history contraction and its physical domain](FULL_HISTORY_FOURIER_PREPARATION.md)

## Many independent observations with a short list of patterns

Imagine making \(R\) independent Bernoulli observations of mean \(x_j(f)\) for each \(j\), conditional on one common \(f\). For integer observation intervals \(I_j\subseteq\{0,\ldots,R\}\), let
\[
   W(f)=\prod_{j=1}^d
      \sum_{k\in I_j}\binom Rk x_j(f)^k(1-x_j(f))^{R-k}.             \tag{1}
\]
It is a nonnegative weight bounded by one. The algorithm can sum this weight over **all** physical words on a prefix, with an optional factor \(e^{2\pi i t\sigma(f)/p}\). Its cost in coordinate transfers is at most \((R+1)^{2d}\) up to polynomial factors in \(d,R\). In particular \(R\) can be linear in the dimension while \(d\) is polylogarithmic.

Indeed \(x_j\) is affine in \(\phi_j,\overline{\phi_j}\). Expand (1) in those two variables for each \(j\). Monomials with the same powers have identical contractions, independently of the order of their factors. For powers \(\alpha_j,\beta_j\), attach the single-digit factors
\[
   \prod_j L_{ij}(a)^{\alpha_j}
             \overline{L_{ij}(a)}^{\,\beta_j}
\]
at the \(i\)-th physical coordinate, and the associated constants outside. The optional root character is one additional single-digit factor. The energy transfer now sums the monomial over the requested domain. This is the symmetric tensor power calculation. Multiplying all the shifts or sampling \(dR\) independent physical words would give different moments.

For \(x=(1+\Re\phi)/2\) or \(x=(1+\Im\phi)/2\), the coefficient \(\ell_1\) norms of the polynomials \(x,1-x\) in \(\phi,\bar\phi\) are at most one. The sum of the absolute expanded coefficients of (1) is at most \(2^{Rd}\). Polynomially many bits in \(Rd,\log M,\log(1/\xi)\) and the input length suffice for absolute error \(\xi\) in each unnormalized prefix sum. One can compute each monomial against the normalized unweighted prefix count and multiply by that exact integer at the end. The bounded local factors permit a telescoping error bound linear in the number of multiplied factors. This accounts for cancellations, including at prefixes with zero mass. The calculation applies also to polynomially many compatible additive physical counters when their joint state count and transition cost are charged. Two half-ball caps and a pinned difference digit are examples when the underlying coordinate data comprise a pair.

## Selecting a useful window with a proved alternative

Let \(0<\gamma\le1/8\), \(0<\delta\le1/8\), and take a grid of centers \(c\) in \([0,1]^d\) with coordinate spacing at most \(\gamma\). For a center \(c\), let \(X^-_c\) and \(X^+_c\) denote the words whose reading vectors are within \(\gamma\) and \(3\gamma\), respectively, of \(c\) in maximum norm. In (1) use \(I_j=\{k:|k/R-c_j|\le2\gamma\}\). Choose
\[
      2d\,e^{-2R\gamma^2}\le(128M)^{-1}.
\]
For \(W_c\) at that center, independence conditional on \(f\) and the binomial tail bound give \(W_c(f)\ge1-1/(128M)\) on \(X^-_c\), and \(W_c(f)\le1/(128M)\) outside \(X^+_c\). The proof uses a union bound for failing any coordinate in the inner box and a single separated coordinate outside the outer box. The intervening region is included in the actual transfer with its true weight. [Hoeffding's inequality](https://www.tandfonline.com/doi/abs/10.1080/01621459.1963.10500830)

Write \(Z_c=\sum_X W_c\) and \(S_c=\sum_A W_c\). Input operations can select a window having high \(S_c/Z_c\), even when the eligible native word and the center were both unknown. Estimate \(Z_c\) by (1). Skip if its estimate is below \(1/2\), using absolute error at most \(1/16\). No center whose inner box contains a word is lost. For the remaining centers use the same independent uniform root probes \(t\in\mathbb F_p\) throughout. For \(L=O(\delta^{-2}(\log p+\log(1/\eta)))\) probes, with confidence \(1-\eta\) the function \(L^{-1}\sum_t\cos(2\pi t g/p)\) differs from \({\bf1}_{g=0}\) by at most \(\delta/16\) simultaneously at all \(g\). This is Hoeffding and a union bound over the \(p-1\) nonzero residues. Integrating against a nonnegative \(W_c\) gives error at most \(\delta Z_c/16\). Using more accurate estimates of numerator and denominator, to absolute error \(\delta/100\) each, therefore gives an estimate of \(S_c/Z_c\) within \(\delta/4\) when \(Z_c\ge7/16\). The same high-confidence event applies to every center and every chosen pattern bank.

Select any center whose estimate is at least \(3\delta/4\). It has \(S_c/Z_c\ge\delta/2\). Prepare its physical state of amplitudes proportional to \(\sqrt{W_c(f)}\) by prefix rotations and check the original word. Here is one finite-precision implementation even when some prefixes have exceptionally small weights. Add a constant \(\lambda=\delta/(1024M)\) to every word's weight. Every nonempty prefix then has total at least \(\lambda\), and its nonemptiness is an ordinary ambient-grade test. Evaluate the modified rotations to the required relative accuracy and telescope their errors. The added total mass is at most \(\delta/1024\); the final success remains \(\Omega(\delta)\). Repetition yields a verified native word with high probability. A fixed-grade preparation at \(B=\mu\) gives a minimum.

If no center is selected, then on the same confidence event **every native word has many foreign neighbors in the measured features**. More precisely, for every center with at least one native word in its inner box,
\[
 |(X\setminus A)\cap X_c^+|
 \ \ge\ \frac{1-\delta}{\delta}
     \left(1-\frac{1}{128M}\right)|A\cap X_c^-|-\frac1{128}.         \tag{2}
\]
For such a center \(Z_c>1/2+1/16\), and failure of the ratio test implies \(S_c/Z_c<\delta\). The total weighted foreign mass is therefore at least \((1-\delta)S_c/\delta\). The inner native words contribute the lower bound on \(S_c\) in (2). Foreign words outside the outer box contribute at most \(1/128\) altogether. Each remaining word has weight at most one. Every feature vector is within \(\gamma\) of a grid center. Thus (2) applies to the same winning word across any selected set of \(d\) readings. It concerns genuine physical words and accounts for unobserved degrees of freedom at the original grade.

There are \((O(1/\gamma))^d\) centers. If the input supplies a catalogue of \(J\) computable patterns, testing all subsets of size at most \(d\) adds at most \((1+J)^d\). For \(d=\operatorname{polylog}n\), \(J,1/\gamma,1/\delta\le\exp(\operatorname{polylog}n)\), polynomial \(\log M,\log p\), and quasipolynomial local arithmetic, the entire search is quasipolynomial. In particular one can use a deterministic catalogue containing the digit-frequency probes \(2^a\) on each individual tree vertex, and prescribed joint patterns on whole paths. The same algorithm accepts other input-computable catalogues within that budget.

There is a deterministic exit for a center with \(Z_c\le K\) at a written budget \(K\). Keep every digit prefix with estimated mass at least \(1/2\), using absolute error \(1/8\). Every inner word survives and at most \(8K/3\) prefixes survive at any depth, by disjointness. Check every returned physical word at the original prime. This also prices signed observations on the resulting list. If every ambient word lies either in the inner box or outside the outer box, the total weight of any bounded sign mark differs from its exact inner-box sum by at most \(1/128\). Exact native marked counts still require either direct enumeration of the window or an absolute price for the native indicator. The root probes alone give an error proportional to \(Z_c\).

The argument removes the cost exponential in the number of tensor copies and permits a quantitative test of all the candidate windows. To conclude a uniform native algorithm from it, one must still rule out the crowding in (2) for some affordable input catalogue, or use those foreign neighbors for a separate preserving operation at bounded total cost.
