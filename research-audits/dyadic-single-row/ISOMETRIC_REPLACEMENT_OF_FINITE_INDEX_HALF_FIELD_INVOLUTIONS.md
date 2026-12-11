# Isometric replacement of finite-index half-field involutions

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n\ge4$, $R=\mathbb Z[\zeta_{2n}]$, and $\tau\zeta=-\zeta$. Let $L$ be a projective $R$-lattice of fixed ring rank $r$, with positive invariant rational inner product. The adjoint always uses this input inner product. For a rational operator $U$ put
\[
 d(U)=[L:L\cap U^{-1}L].
\]
Here the inverse image makes sense for singular operators as well. The following gives an input-only list of exact isometries under a promise about an unknown approximate one.

Suppose $S$ is a rational $\tau$-semilinear involution. Write $a=d(S), b=d(S^*), C=\|S\|_{\rm op}^2$, and $t=C+C^{-1}-2$. Assume
\[
 t<2,\qquad
 8\log_2(ab)\max\bigl(1,\max_{1\le j\le r}{r\choose j}^2t^{2j}\bigr)<n.       \tag{1}
\]
There is a rational $\tau$-semilinear **isometric involution** $V$ with $d(V)\le a^2b^2$. Given $S$, its construction uses ordinary rational matrix operations. From just the marked Gram and a numerical bound $M\ge a^2b^2$, one can find a list including $V$ in bounded-error quantum time $M^{O_r(1)}2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)$. The exponent on the original written size $\beta$ is fixed. The list contains all isometric half-field involutions of index at most $M$ and needs no approximate map as advice. On a unimodular integral source $b=a$, by the equality of the ordinary local Smith invariants of a map and its transpose in dual bases. In particular any polynomial index and any fixed $C<2+\sqrt3$ meet (1) at sufficiently large $n$.

## Recognizing the spectrum from the defect

The adjoint of $S$ is $\tau$-semilinear, by adjointing its relation with the orthogonal scalar mark. Put
\[
 H=S^*S,\qquad A=S-S^*,\qquad D=-A^2=H+H^{-1}-2.
\]
The identities use $S^2=(S^*)^2=1$. The $K$-linear $D$ is rational, self-adjoint and positive semidefinite. Its spectrum in the ordinary real realization is contained in $[0,t]$ because the positive spectrum of $H$ is in $[1/C,C]$. Both $S$ and $S^*$ commute with $D$.

For a $K$-linear $U$, each coefficient of its degree-$r$ characteristic polynomial has denominator ideal of norm at most $d(U)$. At a prime of $R$ put $L$ in a local free basis. The coefficients are sums of principal minors. Every minor has valuation at least the sum of the negative finite Smith exponents of $U$, by exterior powers of the two integral invertible Smith factors. This sum is minus the local length of $(UL+L)/L$. Taking norms proves the bound, including when some Smith entries vanish. For rational linear or semilinear maps $d(U+W)\le d(U)d(W)$ by intersecting domains, and $d(UW)\le d(U)d(W)$ by first requiring $Wx\in L$, then testing its class modulo $L\cap U^{-1}L$. Thus $d(D)\le(ab)^2$.

At every embedding the absolute value of the $j$-th nonleading characteristic coefficient of $D$ is at most $B_j={r\choose j}t^j$. Its squared coefficient norm in the cyclotomic power basis is at most $B_j^2$, by Parseval. For a nonintegral coefficient with denominator norm $N_0>1$, the sharp denominator inequality gives $4\max(1,B_j^2)\log_2 N_0\ge n$. Condition (1) excludes this. Alternatively one can compute these coefficients and test their integrality exactly when the map is given. [Sharp denominator energy bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

Every eigenvalue of $D$ is now an algebraic integer. All its conjugates occur in the ordinary rational characteristic polynomial, so they too belong to $[0,t]$. A nonzero eigenvalue has no zero conjugate. If it differs from one, the norm of its difference from one is a nonzero integer of absolute value strictly less than one, since every conjugate lies in $(0,2)$. Thus the only eigenvalues are zero and one. Self-adjointness gives $D^2=D$. This step establishes integrality of the spectrum. The matrix of the rational orthogonal projector $D$ need not be integral on $L$.

## The exact replacement

Write $i=\zeta^{n/2}$, which is fixed by $\tau$. On $\ker D=\ker A$, $S=S^*$ is already an isometric involution. On $\operatorname{im}D$, $A^2=-1$ and $A^*=-A$, so $iA$ is an isometric involution. Both summands are rational orthogonal $K$-spaces. The operator on their direct sum is
\[
   V=(1-D)S+iA=(3+i)S-(1+i)S^*-SS^*S.                            \tag{2}
\]
It is $\tau$-semilinear. To bound its index require $Sx,S^*Sx,SS^*Sx\in L$, successively at costs at most $a,b,a$. Intersect also with the condition $S^*x\in L$, at cost at most $b$. The rightmost expression in (2) is integral on the resulting sublattice because both scalar coefficients belong to $R$.

If $S,S^*$ preserve $L$, then $D,V$ preserve it. A proper nonzero $D$ splits the original lattice orthogonally and reduces the ring rank in both children. On its image $H^2-3H+1=0$, so that image has even $K$-dimension. Indeed $\sqrt5\notin K$ since $K$ is unramified at five. In particular the unary case under (1) always has $S=V$, even at nontrivial finite index. Under the stronger bound $C<(3+\sqrt5)/2$ the interval for $D$ has upper endpoint below one, which gives $S=V$ at every rank. If $L$ is integral unimodular and $S$ preserves it with $S\equiv1\pmod{2L}$, there is a wider gap. Then $(S-S^*)/2$ is integral, hence $D/4$ has integral spectrum. If $C<3+2\sqrt2$, every eigenvalue of $D/4$ is below one, forcing $S=S^*$. The endpoint is sharp on $R^2$ with coefficient Gram and $S(x,y)=(\tau x+2\tau y,-\tau y)$.

## Finding the isometric involutions without the approximate map

Enumerate all $R$-submodules $U\subset L$ of ordinary index at most $M$. Their count is $O_r(M^{r+1})$. To check it, split one ideal summand $I_1$ from $L$ and write the remaining rank $r-1$ module as $L'$. A submodule is determined by its intersection $J I_1$ with the summand for an integral ideal $J$, its projection $U'\subset L'$, and a homomorphism $U'\to I_1/JI_1$. There are $(NJ)^{r-1}$ such maps by local freeness. The indices multiply. Summing inverse $(r+1)$-st powers of the indices bounds the count by $M^{r+1}\prod_{j=2}^{r+1}\zeta_K(j)$. The dyadic local factor is bounded. Every odd prime ideal has norm at least $2n+1$, with at most $n$ prime ideals of any specified norm. The resulting logarithmic Euler product at two is $O(1+n\sum_{j\ge2n+1}j^{-2})=O(1)$.

For an enumerator, sieve the primes of norm at most $M$, with modular factorization at numerical characteristics at most $M$. Starting at $L$, take kernels of all hyperplane quotients of $U/\mathfrak p U$ of allowed index, deduplicating the resulting submodules by ordinary HNF. Any finite quotient has a composition series, so the search reaches every allowed $U$. Each visited $U$ has at most $M^{O_r(1)}\operatorname{poly}(n)$ tested successors. Its HNF in the original basis has entries bounded by the index up to the original chart change. [Ideal enumeration and zeta bound](../../HIDDEN_SIGNED_IDEAL_SVP.md)

For each $U$, use marked isometry between its Gram with scalar marks $J$ and $-J$ to list the $\tau$-semilinear isometries on $U$. Expand the isometry coset using the fixed-rank finite-group size bound, extend its matrices rationally to $L_{\mathbb Q}$, and verify the square, mark, Gram and original index. Every rational isometric involution $T$ of allowed index preserves $U=L\cap TL$, a visited source. Amplification over the bounded list gives the complexity asserted above. [Marked-isometry cosets and their sizes](SEMILINEAR_ORBIT_COUNT.md) · [Theorem 31.5, primary statement](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L338)

## A rank reduction that retains all original cosets

Suppose $0<\operatorname{rank}_K D<r$. The bound on $d(D)$ supplies a reduction with the original metric and covers every shortest word. This case always occurs for a nonisometric $S$ of odd ring rank under (1), since its nonzero image has even ring rank. No purity of a minimizing word is required.

For any rational orthogonal $K$-linear projector $P$,
\[
 L\cap P^{-1}L=(L\cap\operatorname{im}P)\mathbin{\perp}(L\cap\ker P).
\]
Indeed $Px\in L$ for $x\in L$ implies that both pieces belong to $L$. The index of the orthogonal sum is therefore exactly $d(P)$. Take $P=D$ to get index at most $(ab)^2$. This split itself can be recovered without $S$. Run the same bounded-index submodule search, now listing the scalar-*commuting* isometries on each $U$. For $U=L\cap P^{-1}L$ the isometry $1-2P$ occurs and preserves $U$. For each returned involution form its rational projector, compute both sections in the original lattice, and check properness and the actual index. Any successful split can be used.

Represent all original cosets of the orthogonal sum by HNF. In a nonzero coset the two nearest-point problems are independent in the original inner product, with targets given by the two projections of the negative representative. In the zero coset take the cheaper nonzero shortest word of the two sections. The least result over the cosets is an original shortest word. With a translated target, independent CVP suffices in every coset. This gives at most $2M$ lower-ring-rank searches per split, with no assumption that a particular coset contains a first word. One chooses a verified split before recursing. Integral bases for the sections can be computed at polynomial bit cost: the returned isometry is bounded in $U$-coordinates by the Gram and inverse Gram there, and the two kernels are obtained by rational linear algebra and saturation. Along at most $r-1$ rank drops the fixed original-height exponent is preserved for each fixed $r$. An unrestricted quasipolynomial solver for the remaining affine leaves would be an additional result.

## A rank-two check on original-word recovery

On $L=R^2$ with the coefficient metric use $S=\left(\begin{smallmatrix}1&1\\0&-1\end{smallmatrix}\right)\tau$, with $\tau$ acting entrywise. Then $a=b=1$, $C=(3+\sqrt5)/2$ and $D=1$. Formula (2) gives $V(x,y)=(i\tau y,-i\tau x)$. Its two eigenspaces intersect the lattice in the graphs $y=\mp i\tau x$. Their shortest squared length is two, whereas the original minimum is one. Their sum has index $2^n$, by reducing one graph equation modulo $2R$. Thus replacing the operator supplies an actual isometry but can lose every original minimum if one searches only its pure eigenspaces. An acquired split with small glue can instead be tested using all original cosets. [All-coset half-field recursion and its precise hypotheses](ALL_COSETS_IN_A_FINITE_DEFECT_HALF_FIELD_RECURSION.md)
