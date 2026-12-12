# The index of a short polynomial filter at a split prime

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and
\(P=(p,X-\omega)\), where \(\omega\) has order \(2n\) in \(\mathbb F_p^\times\).
For any nonzero \(f\in P\), enumerating the whole quotient \(P/fR\) requires
\[
       [P:fR]=|\operatorname{Res}(X^n+1,f)|/p
\]
distinct cosets. Indeed, multiplication by \(f\) on the power basis has
this resultant as its determinant, and \([R:P]=p\).

**Theorem.** Suppose \(n\ge512\) and \(2^{n/4}\le p<2^{1+n/4}\).
Every nonzero \(f\in P\) with ordinary polynomial degree at most \(n/8\)
satisfies \([P:fR]\ge\exp(n/50)\). The same holds if the support fits
into a cyclic interval of span \(n/8\) after any odd Galois reindexing:
span \(k\) allows \(k+1\) consecutive power-basis positions. The filter,
its coefficients, the reindexing, and the interval may all depend on
\(p,\omega\). No coefficient-height bound is used.

## The reciprocal resultant controls the actual determinant

For a real integral polynomial \(F\) of degree \(k\ge1\) and nonzero
constant, put \(F^*(X)=X^kF(1/X)\). Suppose \(F,F^*\) have no common
root. Write \(a\) for the leading coefficient, \(\alpha_i\) for the
roots with multiplicity, and \(M=|a|\prod_i\max(1,|\alpha_i|)\)
for the Mahler measure. For every even \(n\ge2\),
\[
  \boxed{\quad
  |\operatorname{Res}(F,X^n+1)|
      \ge |\operatorname{Res}(F,F^*)|\,M^{n-2k}
                      (1-1/n)^{k(k-1)} .\quad}                 \tag{1}
\]
The first factor on the right is a positive integer.

To prove (1), set \(b_i=\max(1,|\alpha_i|)\).
Reflect exterior roots into the closed disk by putting
\(z_i=1/\overline{\alpha_i}\) when \(|\alpha_i|>1\) and
\(z_i=\alpha_i\) otherwise. In fact \(|z_i|<1\): a root on the unit
circle would have its reciprocal among the conjugate roots of \(F\).
Since the roots form a conjugation-stable multiset, the resultant formula
gives
\[
   |\operatorname{Res}(F,F^*)|/M^{2k}
    =\prod_{i,j}\frac{|1-\alpha_i\overline{\alpha_j}|}{b_i b_j}.
\]
Each diagonal factor is \(1-|z_i|^2\). An off-diagonal factor equals
\(|1-z_i\overline{z_j}|\) for roots on the same side of the unit
circle, and \(|z_i-z_j|\) otherwise. The latter is at most the former
because their squared difference in the opposite order is
\((1-|z_i|^2)(1-|z_j|^2)\ge0\).

Put \(t=1-2/n\). On \(|w|\le1\),
\[
       |1-w|\le\frac{2}{1+t}|1-tw|
               =(1-1/n)^{-1}|1-tw|.
\]
The maximum-modulus principle reduces this to the unit circle, where
the squared ratio is \(2(1-\cos\theta)/(1+t^2-2t\cos\theta)\) and
is largest at \(w=-1\). The damped product over all ordered pairs
has logarithm
\[
 \sum_{i,j}\log|1-tz_i\overline{z_j}|
    =-\sum_{h\ge1}\frac{t^h}{h}\left|\sum_i z_i^h\right|^2\le0.
\]
The series converges absolutely. Dividing this product by its diagonal
factors and applying the preceding bound at the \(k(k-1)\) off-diagonal
positions yields
\[
 \frac{|\operatorname{Res}(F,F^*)|}{M^{2k}}
   \le (1-1/n)^{-k(k-1)}
          \prod_{i=1}^k\frac{1-|z_i|^2}{1-t|z_i|^2}.
\]
For \(u\in[0,1)\) and \(m=n/2\), one has
\((1-tu)(1+u+\cdots+u^{m-1})\ge1\).
Indeed \(1-t=1/m\), and every \(u^j\) with \(1\le j<m\) is at least
\(u^m\). Hence each quotient in the last display is at most
\(1-|z_i|^n\). Finally the reverse triangle inequality gives
\[
 |\operatorname{Res}(F,X^n+1)|
      = |a|^n\prod_i|1+\alpha_i^n|
      \ge M^n\prod_i(1-|z_i|^n).
\]
Combining the inequalities proves (1).

## Applying the bound to a native filter

Remove any power of \(X\) from \(f\), since \(X\) is a unit. If its
integer content is divisible by \(p\), then \(fR\subseteq pR\) and
\([P:fR]\ge p^{n-1}\). Otherwise there is a primitive irreducible
factor \(F\) with \(F(\omega)=0\bmod p\). Since \(fR\subseteq FR\),
it suffices to bound \([P:FR]\). Its degree \(k\) is less than \(n\),
so its resultant with the irreducible polynomial \(X^n+1\) is nonzero.

* If \(F^*=\pm F\), both \(\omega\) and \(\omega^{-1}\) are roots
  of \(F\bmod p\). They are distinct. Thus \(FR\) lies in the two
  distinct comaximal evaluation ideals, whose product has index \(p^2\).
  In particular \([P:FR]\ge p\).
* Otherwise irreducibility gives \(\gcd(F,F^*)=1\). Write
  \(\theta=1.324717957\ldots\) for the positive root of
  \(x^3-x-1\). For monic \(F\) (up to sign), Smyth's theorem gives
  \(M(F)\ge\theta\) for a nonzero nonreciprocal algebraic integer.
  If the leading coefficient has absolute value at least two, then
  \(M(F)\ge2\) directly. [Smyth, *On the Product of the Conjugates
  outside the Unit Circle of an Algebraic Integer* (1971)](https://doi.org/10.1112/blms/3.2.169)

For \(k\le n/8\), inequality (1) and
\(\log(1-1/n)\ge-1/(n-1)\) give
\[
 \log [P:FR]\ge
  n\left(\tfrac34\log\theta-\tfrac1{64}-\tfrac14\log2\right)-\log2.
\]
Here \(k(k-1)/(n-1)\le n/64\). The coefficient of \(n\) is
\(0.0219878856\ldots\). The rational bounds
\(\log\theta>0.2809\), \(\log2<0.694\) already give
\(\log[P:FR]\ge n/50\) for every \(n\ge512\). Scalar multiplication
by a signed monomial preserves the ideal \(fR\), and a Galois
automorphism permutes the split primes and preserves indices. This
proves the stated invariance under changes of interval and indexing.

More generally a degree at most \(cn\) gives an exponential lower bound
whenever \((1-2c)\log\theta-c^2-\tfrac14\log2>0\), in particular
for \(c=0.15\). The positive endpoint of this rate estimate is
\(0.15121918\ldots\). The earlier bound on
\(M(F)^n/p\) treated a sufficient proxy for the cost of an affine search.
Inequality (1) rules out a quasipolynomial bound on the actual number of
cosets of any such individually chosen filter. Algorithms pricing many
cosets implicitly, using several generators together, or selecting a
proper subset of cosets by a shortest-vector certificate require their
own complexity analyses. [Earlier Mahler-measure bound](ALGEBRAIC_REMAINDER_FIBERS.md) ·
[Explicit coset algorithm](NATIVE_CARRY_STENCILS.md)

## Exact finite checks

Run `python3 experiments/native_filter_cofactor.py` with standard Python.
It compares iterated root-squaring against independent integer
multiplication determinants in small degrees, checks (1) with exact
Mahler measures or rational enclosures, and tests the damped product
at rational complex points inside and outside the unit circle. A
512-dimensional split-prime example checks the native nonreciprocal,
reciprocal, composite and scalar-content cases. Its primality and root
order are certified directly by modular powers.

For \(F=X^3-X-1\) the independent degree-32 determinant is 7,937
and \(|\operatorname{Res}(F,F^*)|=1\). The distinct reciprocal pair
\(3X^2+4X+5\) and \(5X^2+4X+3\) each gives reciprocal resultant 192
and degree-32 determinant 23,284,190,557,070,039,477,252.
The degree-512 check takes \(p=277\cdot2^{120}+1\) and
\(\omega=3^{(p-1)/1024}\bmod p\). The actual cofactor bit lengths
are 64,195 for the linear filter, 65,046 for the reciprocal filter,
64,197 for the composite, and 65,467 for the constant \(p\).
[Standard-Python replay](../code/experiments/native_filter_cofactor.py)
