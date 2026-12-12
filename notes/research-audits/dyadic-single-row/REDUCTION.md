# One dyadic output coordinate for unrestricted exact shortest-vector search

For dyadic $n$ let $R=\mathbb Z[X]/(X^n+1)$ and let $K$ be its fraction field. At fixed rank $r$ a deterministic polynomial-time single-instance reduction sends exact SVP for any integral invariant positive Gram on an $R$-module, including nonfree modules, to the ordinary coefficient norm on
\[
 \{(x_1,\ldots,x_r,e)\in R^{r+1}:e=\sum_iH_ix_i\pmod{QR}\},\quad
 Q=2^t,\quad H_i=1\pmod{2R}.
\]
The degree is unchanged, $t$ and the output length are polynomial in the written input, and every returned minimizer decodes. The reverse direction is inclusion with target rank counted as $r+1$. The exact optimizer of this one congruence remains open at the requested quasipolynomial cost.

The [earlier dyadic graph](../../DYADIC_GRAPH_LIFT.md) uses $2r$ tracks and includes an arbitrarily short-key variant. One congruence at that width can also be obtained by packing the [saturated graph residuals](../../ONE_HOT_FOURIER_PLACE.md) and taking the modulus above their affordable coefficient bound. The [one split-prime check](../../EXACT_GRADE_ONE_CHECK.md) preserves every exact grade at a different modulus. Here the track count drops to $r+1$ for $r>1$, with all coefficients one modulo $2R$. Rounding can split ties.

## Preparing the coefficient module

Use the deterministic [same-rank coefficient reduction](../../COEFFICIENT_REDUCTION.md). Its approximation preserves minimizers after decoding. For decision at integer cutoff $B_0$ use relative squared-error below $1/[8(B_0+1)]$ and the squared scale times $B_0+1/2$, rounded down. This separates integer grades below and above the cutoff. We now work with a full integral coefficient submodule $L\subseteq R^r$ in its actual coefficient norm. Let $B$ be its integer decision cutoff, or any squared basis-vector length for optimization.

Project $L$ to the first coordinate ideal $I$. For generators $w_j$ with first entries $a_j$, solve $\sum a_j b_j=1$ with $b_j\in I^{-1}$, possible because $II^{-1}=R$. Then $v=\sum b_j w_j$ has first entry one and $Iv\subseteq L$. Subtracting this lift splits the projection. Repeating on the projection kernel gives a triangular field basis with diagonal one and coefficient ideals $I_1,\ldots,I_r$. Their product $\mathfrak d$ is the physical determinant ideal, of norm $c=[R^r:L]$ by the projection indices. In particular $c\mathfrak d^{-1}\subset R$.

To combine ideals $I,J$, allowing fractional ideals, choose $a\ne0$ in $I^{-1}$. Pick $b\in J^{-1}$ such that $aI+bJ=R$. No factorization is needed. For each integer-basis element $b_k$ of $J^{-1}$ assign the remaining primary powers of $aI$ at which $b_kJ$ is a unit. Given remaining ideal $V$, its bad part is $V+(b_kJ)^u$ for $u=\max(1,\lceil\log_2 N(aI)\rceil)$, and its good part is the ideal quotient of $V$ by that bad part. The two parts are coprime. Every prime is served by some $k$ since $J^{-1}J=R$. CRT idempotents for the assigned factors glue these choices to one $b$. If $aI=R$, take $b=0$. Solve $av+bw=1$ for $v\in I,w\in J$. The columns $(v,w)^t,(b,-a)^t$ take $R\oplus IJ$ onto $I\oplus J$, since the inverse uses $ax+by$ and $wx-vy$. Their determinant is $-1$. Combining all the coefficient ideals and $\mathfrak d^{-1}$ yields an explicit $K$-matrix $P$ with
\[
          P R^{r+1}=L\oplus\mathfrak d^{-1},\qquad\det_K P=1 ,
\]
after a column sign if needed. The initial coordinate shears have determinant one. This is a basis parametrization, with energy measured after applying $P$.

Ideal sums, products, and inverse or quotient membership tests use integer HNF or Smith calculations in the power basis. Integer determinants and solutions of the stated rational linear systems have polynomial bit size. Polynomial products have coefficient growth bounded by convolution. The exponents $u$ are polynomial in the written size, and the remaining $V$ divides $aI$. There are at most $n$ trials per pair and a fixed number of pairs. No principality or class-group oracle is required.

Put $m=r+1$. Choose $M=2^{mj}>2c(B+2)$ with the least such positive integer $j$, and form
\[
       A=2^{-j}\operatorname{diag}(1,\ldots,1,M)P\in\mathrm{SL}_m(K).
\]
For $Pz=(v,y)$ its squared energy is $2^{-2j}(\|v\|^2+M^2\|y\|^2)$. A nonzero $y\in\mathfrak d^{-1}$ has norm at least $1/c$. Hence every word through the intended cutoff has $y=0$. The extra coordinate both cancels the ideal class and normalizes the field determinant.

## Approximating a determinant-one matrix by a single dyadic check

Let $C$ be the identity matrix with entries one added at $(m,i)$ for $1\le i<m$. Factor $C^{-1}A=W_1\cdots W_h$ over $K$ into alternating upper and lower unitriangular matrices, starting with an upper one (prepend the identity if needed). Ordinary elimination over the field uses $O(m^2)$ elementary matrices: determinant-one signed swaps and diagonal pairs $\operatorname{diag}(w,w^{-1})$ are products of a constant number of transvections in their two coordinates. For example $U(w)L(-1/w)U(w)$ has off-diagonal entries $w,-1/w$; multiplying by a signed swap gives the diagonal pair. Merge consecutive factors of the same triangularity. The number of factors is bounded at fixed rank. All nonzero field pivots have computable inverses of polynomial written size by rational power-basis linear algebra.

Round each strict triangular entry coefficientwise to multiples of $2^{-k}$. In each immediately adjacent superdiagonal or subdiagonal entry adjust one coefficient by at most $2^{-k}$ to give its numerator odd coefficient sum. Keep the diagonal equal to one. Denote the resulting matrices by $\widehat W_i$, put $\widehat A=C\prod_i\widehat W_i$, $T=2^{kh}$, and $G=T\widehat A$. Then $G$ is an integral matrix over $R$ with determinant $Q=T^m$.

For explicit accuracy, let $V\ge2$ bound the sums of the entrywise coefficient $\ell_1$ norms of $C,A^{-1}$ and of every $W_i$ plus one. This norm is submultiplicative and bounds the real operator norm. Each rounded factor has error at most $2m^2 n2^{-k}$. Take $k\ge j+1$ large enough that this is below one and
\[
   2m^2 n h V^{h+1}2^{-k}<\varepsilon=1/[32(B+1)].
\]
Telescoping gives $\|(\widehat A-A)A^{-1}\|_{\rm op}<\varepsilon$. The exponent $k$ and the written output size are polynomial for fixed $r$; $Q$ can be numerically exponential or larger as a function of the degree alone.

Let $S=R/2R=\mathbb F_2[X]/((1+X)^n)$. An element is a unit in $S$ precisely when its coefficient sum is odd. In $S$ a cleared upper factor $2^k\widehat W_i$ has zero diagonal and unit immediate superdiagonal. Its restriction from the last $m-1$ coordinate axes to the first $m-1$ is an isomorphism, by the triangular minor. A cleared lower factor reverses this statement. Alternation makes the product surject onto the first $m-1$ axes; the pivot minor is a unit already over $S$. The final $C$ makes the last row of $G$ equal to the sum of the preceding rows modulo $2R$.

The unit pivot minor lifts to a unit over $R/QR$, either by Newton inversion or ordinary integer linear algebra. Using those $r$ columns, solve for the unique row $H$ expressing the last row as a combination of the first $r$ rows modulo $Q$. The remaining column satisfies the same relation because $\det G=Q$ and the pivot is invertible. Reduction of the solved relation shows each $H_i=1$ in the full ring $S$. The column module lies in the asserted graph and its ordinary index is $|N_{K/\mathbb Q}(\det G)|=Q^n$. The graph has the same index, since its syndrome map is onto $R/QR$. Thus all graph words, including those outside the decision range, have integral free coordinates $G^{-1}w$.

For the cap use $T^2 2^{-2j}(B+1/2)$, rounded down. On an integral free coordinate $z$, the graph energy divided by $T^2 2^{-2j}$ lies between $(1-\varepsilon)^2$ and $(1+\varepsilon)^2$ times $\|v\|^2+M^2\|y\|^2$, where $(v,y)=Pz$. The lower bound at $B+1$ exceeds $B+1/2$, and the upper bound at $B$ is below $B+1/2$. Every nonzero tag has cost above $B+1$. This proves the decision equivalence including infeasible cutoffs. Throughout the retained ball the scaled error is less than $1/4$, so distinct integer grades stay ordered. For search with an incumbent, recover $z=G^{-1}w$, take $v$ from $Pz=(v,0)$, and apply the input coefficient decoder. This checks the cost of every graph word without listing the graph or its cosets.

## Finite verification and related work

An exact degree-four, three-track replay checks the nontrivial rectangular case. Its two original lanes have minimum $57/400$ with eight signed rotations and its added coordinate has squared cost at least 36. Eleven rounded factors give $Q=2^{2112}$ and a relative operator error at most $2^{-57}$. The replay verifies both unit slopes modulo $2R$, the pivot congruences, the exact index and the full minimum by a global norm comparison. The projective ideal-splitting step of the general proof is not needed for this free fixture. [Three-track executable](../../../code/research-audits/dyadic-single-row/check_three_tracks.gp)

Paz and Schnorr studied reductions to a single congruence for ordinary integer lattices. Here the congruence is over $R/QR$, whose additive group is $(\mathbb Z/Q)^n$. Pellet-Mary and Stehlé relate approximate ideal SVP and NTRU, and De Micheli, Micciancio, Pellet-Mary and Tran study same-rank reductions to free modules. The present statement concerns exact optimization with one additional track and the indicated dyadic congruence. [Paz and Schnorr](https://doi.org/10.1007/3-540-18088-5_33) · [Pellet-Mary and Stehlé](https://eprint.iacr.org/2021/821) · [De Micheli, Micciancio, Pellet-Mary and Tran](https://eprint.iacr.org/2023/886)
