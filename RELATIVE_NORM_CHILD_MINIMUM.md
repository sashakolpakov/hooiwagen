# Which relative-norm children can contain a product in their guaranteed ball?

Let $K=\mathbf Q(\zeta_{2n})$ for dyadic $n$, $R=O_K$, and write $j$ for complex conjugation. Take a canonical unimodular ideal $I=J/\bar J$ with squared length $q_K(x)=\operatorname{Tr}_{K/\mathbf Q}(x\bar x)/n$. Every ideal with $I\bar I=R$ has this form by pairing the conjugate prime divisors. For any subgroup $S$ of $\mathrm{Gal}(K/\mathbf Q)$, put $E=K^S$, $m=|S|$, $d=[E:\mathbf Q]$, and
\[
 A=(x)/I,\qquad z=N_{K/E}x,\qquad B=N_{K/E}I.
\]
For a nonzero $x\in I$, $A$ is an integral ideal of class $[I]^{-1}$ and $NA=|N_{K/\mathbf Q}x|$. The norm is the positive absolute ideal norm. $B\bar B=O_E$ and $N B=1$. We distinguish the raw energy $q_E(z)=\operatorname{Tr}_{E/\mathbf Q}(z\bar z)/d$ from its ratio to an ordinary Euclidean determinant.

## A universal exclusion in the canonical metric

If $[I]\ne1$, **every relative norm of every nonzero word has integer squared energy at least three**, for every choice of $S$. The same conclusion holds for the product of any nonempty multiset of Galois conjugates of the same word, measured back in $K$. Indeed, write $L=\prod_{\sigma\in S}\sigma I$ and regard $z$ as a word of $L$ in $K$. Since $L\bar L=R$, the canonical Gram is integral: normalized trace extracts the constant coefficient of every Hermitian pairing. In particular $q_E(z)=q_K(z)$ is a positive integer. If it is one, AM–GM gives $N_{K/\mathbf Q}(z\bar z)=1$. If it is two, the integral orbit lattice $zR$ has squared minimum at most two. The dyadic rank-one small-energy classification gives an isometry to $(1-\zeta_{2n})^a R$ in the canonical metric, for some $a$. Comparing covolumes gives $|N_K z|=2^a$. In either case $(NA)^m=|N_K z|$ is a power of two. The only prime above two is principal, whence $A$ and therefore $I$ are principal, a contradiction. [Rank-one small-energy classification](SMALL_ENERGY.md)

In the standard dyadic cyclotomic child the power basis of $O_E$ is orthonormal. Its normalized squared determinant is one, as is that of $B$. Thus the whole-ball guarantee at $1.733615$ cannot recover even one nonzero product of a nonprincipal canonical parent. In these canonical classes this also holds for every parent with squared minimum greater than one. In fact if $I=J/\bar J$ is principal then $[J]$ is $j$-fixed. In the odd-order dyadic class group, $[J]^2$ is the extension of the norm class from $K^+$ and squaring is bijective. Thus $J=t C R$ for a real-subfield fractional ideal $C$, and $I=(t/\bar t)R$ is isometric to the cube. Conversely this cube has a minimizing generator with every relative product of squared length one. [Oddness and ambiguous-class descent](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) · [Norm-child whole-ball algorithm](RELATIVE_PRODUCT_VALUE_LIFT.md)

## All degrees and all invariant reweightings on typical classes

For an arbitrary subfield the Euclidean normalized squared determinant of its ring in the normalized trace metric is
\[
      g_E(O_E)=|\operatorname{disc}(E)|^{1/d}/d\le m,
\]
by the discriminant tower and $|\operatorname{disc}(K)|^{1/n}=n$. In particular $g_E(O_E)$ need not be one in a nonstandard subfield. For any totally positive child multiplier $\beta$ in the conjugation-fixed part of $E$, AM–GM and the determinant formula give the sharp comparison
\[
 \frac{q_\beta(z)}{g_\beta(B)}
 \ \ge\ \frac{(NA)^{\,2m/n}}{g_E(O_E)} .
\]
Here $g_\beta(B)=g_E(O_E)\operatorname{GM}_E(\beta)$. Equality is attained by the hindsight choice $\beta=(z\bar z)^{-1}$. Thus even with the best invariant metric separately for each word and cut, this determinant floor is exact. The minimizing multiplier in this formula is an existence statement and generally depends on the unknown word.

The subgroup $\mathcal H=(1-j)\mathrm{Cl}(K)$ has size $n^{n/4}e^{O(n)}$. The number of integral ideals of norm at most $X\le n^{n/2}$ is at most $X e^{O(n)}$, uniformly in $n$. Indeed use the zeta-function at $s=1+1/\log n$. The degree-one odd primes lie above $p\equiv1\bmod 2n$ and contribute $O(\log n)$ to its logarithm. Higher residue degrees contribute at most $O(n\sum_p p^{-2})$ and the dyadic prime contributes $O(1)$. Also $X^{s-1}\le e^{n/2}$. Each integral $A$ represents exactly one inverse class. Choosing $X=e^{-kn}n^{n/4}$ with a sufficiently large absolute $k$ therefore gives
\[
  \frac{q_\beta(N_{K/E}x)}{g_\beta(B)}
          \ge \frac{(c\sqrt n)^m}{g_E(O_E)}
          \ge \frac{(c\sqrt n)^m}{m}
\]
for some absolute $c>0$, simultaneously for all nonzero $x$, all subgroups and all such $\beta$, outside a fraction $e^{-\Omega(n)}$ of $\mathcal H$. No union over degrees or metrics enters. Intersecting with the existing class-minimum theorem gives the same conclusion on a set where the ordinary parent minimum is $\Omega(n)$. For a fixed constant cutoff $T$, any class where a product passes it under any such reweighting at any $m\ge2$ must have $NA\le (Tm)^{n/(2m)}=e^{O_T(n)}$ for some $A$. The fraction of these classes is at most $n^{-n/4}e^{O_T(n)}$. [Class size and linear minimum](IDEAL_CLASS_MINIMUM.md) · [Ideal count](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

For fixed $m$ the scalar folded-value theorem gives stronger energy exponents in the original canonical metric. Since $\mathrm{Gal}(K/\mathbf Q)/\langle j\rangle$ is cyclic, all subgroups of a given image order induce the same real norm. With $b=x\bar x$, if $j\notin S$ then $z\bar z$ is exactly the degree-$m$ real fold of $b$. If $j\in S$, it is the square of the degree-$m/2$ real fold. Consequently the typical lower bounds for $q_E(z)$ are respectively $\Omega_m(n^{(m+1)/2})$ and $\Omega_m(n^{m/2+1})$. The all-degree estimate above additionally permits choosing arbitrary invariant child metrics. [Fixed-fold class bound](FOLDED_MINIMUM_CLASS_BOUND.md)

These inequalities quantify the determinant threshold needed for a guaranteed whole-ball call to include a specific relative norm. They do not lower-bound the time to solve the parent, to locate a product by other means, or to acquire a parent line without listing its product. On arbitrary nonstandard fixed fields one must keep the factor $g_E(O_E)$ when using an absolute Euclidean determinant. For the real half-field cut alone one also has $q_E(x\bar x)=\operatorname{av}_K (x\bar x)^2\ge q_K(x)^2$ on every individual input.
