# Normalized-minimum amplification preserving every shortest cofactor

Alexander Kolpakov

Let $R_n=\mathbb Z[Y]/(Y^n+1)$ for dyadic $n$. Let $L$ be any rank-$r$ projective $R_n$-lattice with positive integral Gram $G$ and isometric scalar mark $Y$. Write $\mu$ for its squared minimum and $g=(\det G)^{1/(rn)}$. For fixed $0<\beta<1/2$, exact search in fixed rank reduces to instances with $\mu/g\ge N^\beta$ in field degree $N=\operatorname{poly}_{r,\beta}(n)$. All minima and their cofactor ideals are retained.

## One extension

Choose dyadic $s\ge4$, $M=\lfloor\sqrt{s}\rfloor$, $\lambda=s+1$, with $n>M(s-1)(M-1)$. Set $N=sn$, $X^s=Y$. Use the extended module with its initial orthogonal sum of the $s$ copies $X^aL$ and write $q_\perp=\sum_a q$. Multiplication by $X$ cycles the blocks, applying $Y$ on wrap. Define
$$
f_j=\sum_{i=0}^{s-1}X^{(sj+1)i},\quad 0\le j<M,\qquad
q'(z)=\lambda q_\perp(z)+\sum_{j<M}q_\perp(f_j z).
$$
The Gram is positive, integral and invariant. A single block costs $Cq(u)$ where $C=\lambda+sM$. For $k$ occupied blocks and an output position $b$, put $i_a=(b-a)\bmod s$ in $[0,s-1]$. The $j$th row reads the block values multiplied by $Y^{ji_a}Y^{[a>b]}$. The wrap factors are independent of $j$. For $k\le M$, any $k$ rows determine all $k$ blocks over the old field. Indeed the determinant in an indeterminate $T$ has entries $T^{ji_a}$ and a unique highest term by strict rearrangement of distinct rows and exponents. Its degree is at most $k(M-1)(s-1)<n$. It stays nonzero at $T=Y$. This works coordinatewise in arbitrary rank.

At each output position at least $M-k+1$ rows are nonzero and cost at least $\mu$ each. The resulting bound in units of $\mu$ is $\lambda k+s(M-k+1)=C+(k-1)(\lambda-s)$. For $k>M$ the guard alone costs at least $\lambda(M+1)\mu>C\mu$. Thus the complete shell is exactly the single blocks $X^a u$ for all old minima $u$, and $\mu'=C\mu$.

## Determinant

Set $h=\lambda+\sum_j f_j\bar f_j$. The adjoint of $X$ is $X^{-1}$, so the new Gram is the initial Gram times multiplication by $h$. Consequently $g'/g=\operatorname{GM}_{K_N}(h)$ in every rank.

For a uniformly chosen embedding $X=e^{i\theta}$ let $Z_j=|f_j|^2$. The odd integer $sj+1$ permutes the odd embedding angles. The finite geometric series gives
$$
\sqrt{Z_j}\le\min(s,1/|\sin((sj+1)\theta/2)|).
$$
Counting equally spaced angles gives $\Pr(\sqrt{Z_j}\ge t)\le c/t+c/N\le 2c/t$ for $1\le t\le s$, and zero for $t>s$. Hence $\mathbb E\min(Z_j,T)\le c_1\sqrt T$ for $T\ge1$. On $\sum_j Z_j\ge T$ the sum of those truncations is at least $T$. Thus $\Pr(\sum_j Z_j\ge T)\le c_1 M/\sqrt T$ with arbitrary dependence. In the tail integral for $\log(1+\sum_j Z_j/\lambda)$ the integrand is at most $c_2 e^{-t/2}$ for $t\ge1$, since $M\le\sqrt\lambda$. Its integral is bounded by an absolute constant. Consequently $g'/g\le c_3(s+1)$ and the gain in $\mu/g$ is at least $c_4\sqrt{s}$ for absolute positive constants.

## Iteration and cost

Choose $\beta<\alpha<1/2$ and then a constant dyadic $s$ large enough that the gain is at least $s^\alpha$. Unary sources satisfy $\mu/g\ge1$ by Hadamard on the independent scalar orbit of a shortest vector. In higher rank use the [canonical filtration algorithm](HN_DECODING_INDEX.md). If the first squared slope is $\sigma_1$ and that term has ordinary rank $D_1$, then $\sigma_1\le\mu\le D_1\sigma_1$ by semistability and Minkowski. Keep the largest prefix whose squared slopes are at most $D_1\sigma_1$. Any vector projecting nontrivially onto a later quotient costs strictly more. The prefix determinant root is at most $D_1\sigma_1$, so its normalized minimum is at least $1/(rn)$. The step can lower rank. It keeps every minimum and its prime divisibility, since the quotient is projective.

Iterate until $s^{k(\alpha-\beta)}\ge r n^{1+\beta}$. Then $N=ns^k$ is polynomial in $n$ and the ratio is at least $N^\beta$. Small initial degrees may first be extended orthogonally to the fixed minor bound, with the occupied block retained for decoding. All constants for choosing $s$ are effective by the angle count and tail integral. After $k$ steps, the expanded filters have coefficient sums at most $s^k$; the number of terms in the quadratic form including guard repetitions is at most $(\lambda+M)^k$. Both are polynomial in $N$. Powers of the final mark act on the original blocks by powers of the original mark of exponent below $2n$ and hence of polynomial written bit length. Construction and decoding take polynomial time in the written size and $N$ after filtration. For unary sources this preprocessing is deterministic polynomial. For higher rank charge also the quantum quasipolynomial filtration.

For a unary ideal $I$, the cofactor of $X^a u$ is exactly $((u)I^{-1})R_N$ since $X$ is a unit. In higher rank use the image ideal of all linear functionals evaluated on $u$; duals of finite projective modules commute with extension. Starting from the coefficient cube gives growing examples for which **no** proper prime subideal contains any shortest vector. These examples have a known shell. The earlier [binary construction](../../SHARP_BINARY_NEAR_ISOMETRY.md) already gives growth with a primitive shell. The larger exponent uses the filters simultaneously. For a canonical ideal the [rational multiplier construction](CANONICAL_AMPLIFICATION_MULTIPLIER.md) preserves the complete shell in the canonical metric. The separate [prime-overideal construction](GRADED_PRIME_AMPLIFICATION.md) attains a larger gain by changing the module.

The [Fourier proof](FOURIER_AMPLIFICATION.md) strengthens the cofactor-preserving exponent to every fixed value below one. It uses sparse Fourier measurements and a separate bound for words with many occupied blocks.

## Exact replay

In the degree-8 input (1−Y)R with its coefficient metric, each block has even coefficient sum. There are 112 source words of squared length two. At s=4, M=2 and guard weight 5 we enumerated all 80,256 nonzero candidates, priced each in both coefficient coordinates and the written degree-32 Gram, and checked the marked isometry entry by entry. Exactly 448 words attain 26. The cheapest mixed energy is 32, attained 64 times. Outside the guard the cost is at least 34. The [standard Python replay](../../../code/research-audits/dyadic-single-row/check_metric_amplification.py) reconstructs the Gram and prints the full histogram. The growing-degree determinant estimate above is analytic.
