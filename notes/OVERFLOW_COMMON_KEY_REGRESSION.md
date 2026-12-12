# Learn joint physical equations at the first rounded overflow

Run the rounded singleton transfer at exact energy \(B\) with a declared live-width cap \(K\), using the original prime and evaluation row. At the first pass that exceeds the cap, finish this one pass. The previous guard ensures at most \((2h+1)K\) generated states per layer, where \(h=\min(n,B)\). Scale one itself has at most \(B+1\) states per layer. This records the entire reached, backward-live directed graph. The marked paths are genuine physical records of the requested energy, though their exact native residue has yet to be tested. A true native path always survives. [Rounded guards and resource bound](NATIVE_INTERVAL_REFINEMENT.md#charging-both-children)

Fix an input-computed bridge layer. For each live state \(v\) there, and each reachable terminal state \(\tau=(B,t)\), let \(X\) be all actual prefix paths to \(v\) and \(Y\) all actual suffix paths from \(v\) to \(\tau\). The states already enforce the local and accumulated physical energies, so every concatenation has the original grade. The raw edge mark is the signed rounding error \(\varepsilon=Qw_i a-pz_i\) from the actual pass. There are only a small menu of exact native error totals \(T=p(Qb-t)\) for integer \(b\) in the terminal's attained error range. A complete path through \((v,\tau)\) is native exactly when its left and right errors sum to one of those totals. This follows from \((pt+\sum\varepsilon)/Q\) being an attained integer congruent to the original evaluation. In a chart with written \(T\), write \(u=E_L(x)\) on the left and \(u'=T-E_R(y)\) on the right. The actual join is \(u=u'\).

## Cancel one polynomial using separate child moments

Let \(\ell_L,\ell_R\) be linear readings of the left and right physical digits. Fit one polynomial \(g\) of degree at most \(d\) and one constant \(c\) with equations
\[
        \ell_L(x)=g(u(x)),\qquad
        \ell_R(y)=c-g(u'(y)).
\]
On a true pair the polynomial cancels, giving the exact physical equation \(\ell_L(x)+\ell_R(y)=c\), without computing its shared key. The raw score row may have exponentially large coefficients. No equality query on a large-score fibre enters this calculation.

One can acquire all such equations jointly. The unknowns are the \(n\) physical row coefficients, the \(d+1\) coefficients of \(g\), and \(c\). Form the rational Gram matrix of the following two families of rows:
\[
\begin{split}
   &\big(x,0,\ -1,-u,\ldots,-u^d,\ 0\big) &&(x\in X),\\
   &\big(0,y,\ 1,u',\ldots,(u')^d,\ -1\big) &&(y\in Y).
\end{split}
\]
These rows need not be listed. The matrix entries are scalar moments through degree \(2d\), coordinate marks times scalar moments through degree \(d\), and unmarked second physical moments within each side. At an edge add the written scalar shift by the binomial formula and update physical marks for the new digit. This gives each left moment table in one forward graph pass and each right table in one backward pass per eligible terminal, over actual digit paths. The replacement \(u'=T-E_R\) is another known shift and sign in the moment arithmetic. The Gram is an exact sum of outer products, so its kernel consists exactly of the common polynomial identities. Project that kernel to the physical row and constant, and row-reduce the resulting equations. No matching pair, chosen native word, or common error label is needed to build it.

At \(d=0\) this gives precisely the affine equations valid on the product \(X\times Y\) without the key match. Higher \(d\) can give strictly more constraints. The additional rank at degree \(d\) is at most \(d\), since the constant-predictor subspace is cut out by setting the \(d\) nonconstant coefficients to zero before projection. A single additional equation can still certify a chart empty when it conflicts with an existing affine, integral, or native condition. Integer normal form can retain finite-index consequences from the same two child feature families. Independently acquired small-modulus matching hulls can further cut the section. [Integral continuation](INTEGRAL_OVERFLOW_SECTIONS.md)

## Discharge every chart, including the false ones

For each \((v,\tau,T)\), use the resulting affine equations in the original physical coordinates. HNF fixes the integral affine section and intersects it with the original native congruence. For example, homogenize with one integer coordinate \(z\), include the original prime row with coefficient zero on \(z\), and take the exact fibre \(z=1\). An inconsistent affine equation, an empty integral fibre, or a failed original energy test excludes the whole chart. If the section survives, price its physical affine ball, verifying each output's exact grade and chart path. Every true word in the overflowing graph survives at its unique bridge and terminal target.

The terminal state count is at most \(h+1\) for a singleton, and each terminal has at most \(1+h\) targets because the error range has diameter at most \(hp\). Thus the chart menu and all Gram preparations are polynomial in the paid graph width, \(n,B,d,\log p\). Moment bit lengths are polynomial in the raw score bit length, \(n,d,\log B\). For an affine dimension \(a\), choose \(a\) physical pivot coordinates. They uniquely determine the entire word on the affine flat. Enumerating their integers in \([-\sqrt B,\sqrt B]\), followed by exact lift and membership checks, costs \((1+2\lfloor\sqrt B\rfloor)^a\operatorname{poly}(\text{input bits})\). Thus the complete decision and listing are quasipolynomial with polynomial \(B\), polylogarithmic \(a\), and a quasipolynomially capped rounded search. Alternatively any independently verified total affine flag budget can be used. A continuation beyond its declared cap is unresolved. These moment equations need not leave a small affine dimension on every input.

## Charge exceptional partial paths when the fit is approximate

For written integer rows \(\ell_L,\ell_R\), use exact rational least squares instead of a zero residual. Let \(E_L,E_R\) be the unnormalized sums of squared pointwise errors of the two predictions. One may weight both sums by \(P(u)^2\) and \(P(u')^2\), respectively, for a written polynomial \(P\) with \(|P|\ge1\) on the intersection of the two compatible scalar intervals. Prefix and suffix extrema compute that interval. All weighted fits use the same marked transfer with a larger degree. A record outside the common interval cannot contribute a true pair.

At any true pair whose two errors are each less than \(1/4\) in absolute value, the integer \(\ell_L(x)+\ell_R(y)\) differs from \(c\) by strictly less than \(1/2\), and therefore equals its predetermined nearest integer. The number of exceptional partial records in the compatible interval is at most \(16(E_L+E_R)\). This price uses partial populations even when one bad record has many possible opposite completions.

Locate every exception by a marked prefix descent on its own side. The squared loss is nonnegative at every path. Keep a prefix only when its exact residual sum is at least \(1/16\); at each depth there are at most \(16E_L\) or \(16E_R\) such disjoint prefixes. Their sums use previously priced suffix moments shifted by the fixed prefix reading. Terminal verification checks the actual scalar window and squared error. An explicit budget on the residual bounds the number of tested prefixes, including unsuccessful ones and both halves.

For each exceptional record the needed opposite key is now an actual named scalar, \(T-E_L(x)\) or \(T-E_R(y)\). Charge the corresponding named opposite solver for all such calls, including no-lift queries. Any pair having an exception is covered by these named fibres. All other native pairs are covered by the new affine equation. This statement is useful when the named opposite lifts and the resulting affine continuation are affordable. The exact zero-residual replay below does not use this exception solver.

## Use the same moments to name every shared key

Fit a scalar polynomial \(g\) to label zero on the left and label one on the right. Write \(V\) for the measured total squared loss,
\[
                      V=\sum_{x\in X}g(u(x))^2
                           +\sum_{y\in Y}(1-g(u'(y)))^2 .
\]
This price uses no physical marks or attained labels. For analysis, if a score \(s\) occurs \(a_s\) times on the left and \(b_s\) times on the right, its term in the loss is at least \(a_sb_s/(a_s+b_s)\). This follows by minimizing over its one independent real fitted value. Hence a loss \(V<1/2\) proves the chart empty, and in general there are at most \(2V\) distinct shared scores.

The same loss names the scores constructively. At a shared key \(s\), at least one of \(|g(s)|\) and \(|1-g(s)|\) is at least \(1/2\), so a record on the corresponding side has squared residual at least \(1/4\). On each side perform the nonnegative marked prefix descent with threshold \(1/4\). This visits at most \(4V\) heavy prefixes per layer and returns at most \(4V\) partial records. Evaluate their actual keys and check the opposite named fibres. Every shared key occurs among these proposals. The entire branch price is polynomial in the paid graph, the degree and \(1+V\), plus all opposite named-fibre costs. This is a two-sided readout from a small absolute loss, even when both scalar intervals overlap and both separate supports are large. A large loss leaves this test unresolved.

## Finite native replays

At \((n,p,\omega)=(8,337,191)\), grade six and cap 45, the first overflow is at \(Q=32\) and width 60, with at most 81 generated states per layer in the overflowing pass. Choosing the widest bridge layer gives 101 bridge-terminal-target charts. Linear predictors add one affine equation on 97 charts and exclude 28 charts when intersected with the original native lattice. The remaining exact affine walks visit 39 nodes and return all 16 shortest words. Quadratic predictors exclude 72 charts and lower affine visits to 20. Independent child affine hulls, the degree-zero control, exclude 20 charts and make 116 affine visits.

At \((16,641,160)\), grade four and cap 100, the first overflow is at \(Q=128\), width 127 and generated width 192. There are 229 charts. Linear predictors add an equation on 217 charts and exclude 116 affinely. Quadratic predictors exclude 145 charts. Exact original affine search makes 429 visits at degree zero, 300 at degree one and 246 at degree two. All recover the same 96 shortest words. Independent native matching checks every output and certifies the lower grades empty on both fixtures. These visits are in addition to chart Grams, the guarded passes, HNF and the marked arc updates counted by the replay.

As a local check, the first occupied linear-regression examples with both chosen coordinate readings varying give \(x_0+x_5=0\) at \(p=337\) and \(x_4+x_{13}=0\) at \(p=641\). The corresponding Cartesian trial sets contain four and eight paths. Both equations preserve their two and four true joins and remove two and four foreign concatenations. Exact residuals are zero. [Replay](../code/experiments/overflow_regression_cuts.py)
