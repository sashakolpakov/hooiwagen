# Selecting a half-degree direction over the native residue field

Let $n$ be dyadic, $2^{n/4}\le p<2^{n/4+1}$ a prime, and $\omega$ of order $2n$ modulo $p$. Use squared coefficient length $q$ on the ideal $I=\{f:f(\omega)=0\bmod p\}$. Write $n=md$, $\eta=\zeta^d$, $\theta=\omega^d$ and $G=\mathbb Q(\eta)$. Then
$$
 f=\sum_{i<d}\zeta^i z_i(\eta),\qquad q(f)=\sum_i q(z_i).
$$
The following searches select actual integral witnesses. Their faster bounds require a rank condition on a minimum. The final counting argument quantifies that condition on the native prime family. A polynomial basis also permits many shared parameters when the coefficient blocks are small. [Algebraic chart search](ALGEBRAIC_CHART_SEARCH.md)

## An exact pair of children

For $d=4$ put $Z_{ij}=z_{i+2j}(\theta)$, $0\le i,j<2$. The original equation is
$$
 (1,\omega)Z(1,\omega^2)^{\mathsf T}=0.
$$
If $Z$ has rank at most one, either $(1,\omega)Z=0$ or $Z(1,\omega^2)^{\mathsf T}=0$. This includes $Z=0$. Thus either every column or every row supplies a genuine zero-syndrome vector. Their coefficient supports are disjoint, so every nonzero such $f$ yields a nonzero child of no greater energy. Conversely every word supported on one row or column has residue rank at most one. A root shift identifies the two row lattices, and likewise the two columns.

**The minimum on the whole rank-at-most-one stratum equals the smaller of two actual child minima.** The children have additive dimension $n/2$, ring rank two over $G$, and checks $a(\theta)+\omega b(\theta)=0$ and $a(\theta)+\omega^2 b(\theta)=0$. A winning child vector immediately lifts by placing its two blocks in their original positions. Any global minimum with this residue rank is supported entirely on one row or one column.

## Recovering small modular ranks from pivot blocks

Choose the largest dyadic $m\le n$ with $p^{1/m}>3\sqrt B$. At $B=\Theta(n)$ this gives $m=\Theta(n/\log n)$ and $d=\Theta(\log n)$. Each supplied residue $s\in\mathbb F_p$ has at most one block of energy at most $B$. The degree-$m$ child ideal has normalized determinant $p^{1/m}$ and is semistable. Its released list decoder at parameter 3 recovers the block in quasipolynomial time. Alternatively enumerate the entire $m$-dimensional block ball at the cost specified below. [Child decoding argument and theorem](SPLIT_PRIME_DESCENT.md)

Index $z_i(\theta)$ by the $k=\log_2d$ bits of $i$. At each cut $j$, make a matrix with prefix bits on the rows and suffix bits on the columns. Write $r_j$ for its rank and $r=\max_j r_j$, with $r_0=r_k=1$ for a nonzero tensor. The zero tensor decodes to the zero word. Guess the ranks and pivot row and column sets $I_j,J_j$ of size $r_j$. Enumerate the actual integer coefficient words at the distinct block positions in these matrices:
$$
 A_j=T[I_j,J_j],\qquad B_j(v)=T[I_{j-1},v,J_j],\quad v\in\{0,1\}.
$$
Use empty endpoint indices. The union of these $s$ positions has **total** energy at most $B$. For invertible pivots the prediction for a bit string is
$$
 B_1(v_1)A_1^{-1}B_2(v_2)A_2^{-1}\cdots A_{k-1}^{-1}B_k(v_k).
$$
For the true ranks and pivots, restriction to $J_j$ gives the coordinates of any prefix row in the basis $I_j$ after multiplying by $A_j^{-1}$. Successive applications prove the prediction formula. Lift every predicted residue, then verify the original congruence, energy and ranks.

Guessing ranks and indices costs $d^{O(r\log d)}$. Since $r_j\le\min(2^j,2^{k-j},r)$, summing the geometric end ranges and the middle plateau gives
$$
 s=O\!\left(r^2[1+\log(d/r^2)]\right).
$$
Unit-cube enlargement bounds the number of integer points of energy at most $B$ in dimension $h$ by $\exp(O(h[1+\log(1+B/h)]))$. Prefix enumeration of this ball costs polynomial work per emitted word. Apply the bound with $h=ms$ for the pivot words and $h=m$ for an optional deterministic block decoder. In particular, at bounded $r$ and $B=\Theta(n)$ the full cost is $\exp(O(n(\log\log n)^2/\log n))$ times a polynomial in the input size. Any $r=o(\sqrt d)$ still gives subexponential total work. These bounds recover an exact global minimum under the indicated rank promise on some minimum.

## A parameter chosen using the original prime equation

Multiply residue $i$ by $\gamma_i(U)=U^{i^2}$ before taking ranks, where any $U\in\mathbb F_p^*$ is allowed. More generally the same algorithm accepts supplied rational masks $\gamma_i(U)\in\mathbb F_p(U)$ of bounded degree, including masks computed from the input prime. Charge their construction. Require each mask to be defined and nonzero at the parameter.

Guess the same **unmasked** short pivot words, build their masked entries symbolically, and interpolate the predicted **unmasked** residues $R_i(U)\in\mathbb F_p(U)$. For the displayed mask a common denominator is $U^{(d-1)^2}\prod_j\det A_j(U)$, and numerator and denominator degrees are $O((1+kr)d^2)$. For general masks first clear their common denominator; degrees remain polynomial in $k,r,d$ and the supplied degrees. Keep all original zero/pole and pivot guards even if rational functions simplify.

Form the numerator of $\sum_i\omega^i R_i(U)$. If nonzero, its linear factors give all eligible parameters. If it vanishes identically and some $R_i$ is nonconstant, guess one more bounded coefficient block $y$ and solve $R_i(U)=y(\theta)$. This polynomial is nonzero. If all $R_i$ are constant, any parameter avoiding the guards gives the same predictions. Testing one more field value than the guard degree suffices when the field is larger, and otherwise the field itself is small. At each surviving parameter decode and verify every block, energy, congruence and masked rank. Polynomial-time randomized finite-field root finding with amplified error suffices; splitting the error over the explicit number of calls costs polynomial overhead. Thus the preceding asymptotic bounds hold for the smallest rank over **all $p-1$ choices** with at most one extra short block and polynomial arithmetic overhead.

At $n=64$, $p=120193$, $\omega=83888$, the minimum is four, and all 128 shortest vectors form one root orbit. A representative is $1+\zeta^2-\zeta^{11}-\zeta^{37}$. Every minimum occupies all four residue classes modulo four, so the unmasked rank-one children miss the entire minimum shell. The representative's block residues are $(1,54632,1,22848)$, with unmasked determinant $88409\bmod p$. The masked determinant forces $z_3=z_1z_2/(z_0U^4)$. Substitution in the native equation gives
$$
 U^4=-\frac{\omega^3 z_1z_2}{z_0(z_0+\omega z_1+\omega^2z_2)}
     =27736\bmod p.
$$
One solution is $18294$, which works for 32 members of the orbit. The replay discovers all 128 minima from guesses of three unit pivot blocks and two Tonelli–Shanks square roots. Every four-nonzero-block vector at energy four has one signed monomial per block, so this finite decoder is exact. The replay also exhausts the smaller shells. In this four-block example the native linear equation already determines the fourth residue once three are supplied. The gain exhibited by the example is coverage of a minimum missed by the original rank-one test. [Exact replay](../code/experiments/modular_tensor_directions.py)

## Why one chirp does not cover typical dense inputs

Fix $B=cn$ with $c>0$ constant and the above range of $m,d$. Except for a vanishing fraction of the eligible primes, every nonzero native word of energy at most $B$ has maximal unfolding rank $\Omega(\sqrt d)$ even after optimizing the displayed chirp. Here is a counting proof that allows the witness, pivots and parameter to depend on the prime.

Lift each guessed word to $\mathbb Z[\eta]$, preserving the integral chirp $U^{i^2}$. Write the formal interpolation over $G(U)$ as $N_i/D$. A nonzero determinant at a valid parameter implies a nonzero formal pivot. Degrees and coefficient log heights at every embedding are polynomial in $n$: each true pivot block has embedding magnitude at most $\sqrt{mB}$, and each adjugate or determinant product uses $O(1+kr)$ factors with polynomial log combinatorial overhead.

If all predictions are constant over $G$, they fix one rational word, outside primes dividing the norms of their scalar denominators. If any true block differs, guess it; its nonzero scalar discrepancy vanishes above $p$. Otherwise the reconstructed word is an exact nonzero $f$, and $p$ divides its nonzero absolute field norm. Each case gives polynomially many primes per payload.

Otherwise choose a nonconstant $N_j/D$ and guess the true block $z_j$. Let $P=N_j-Dz_j$ have leading coefficient $a\ne0$. Primes dividing $N_{G/\mathbb Q}(a)$ give only polynomially many exceptions. A nonzero constant $P$ has no remaining roots. For degree $h>0$, the polynomial $a^{h-1}P(T/a)$ is monic in $\mathbb Z[\eta][T]$. Its monic irreducible factors over $G$ remain integral by integral closedness. Their coefficient heights at every embedding have polynomial bit length by Cauchy's root bound and elementary symmetric functions. Some factor $H$ vanishes at $T=a(\theta)U$ modulo the actual prime. With $C$ a common degree bound, put $N_i'=a^C N_i(T/a)$, $D'=a^C D(T/a)$. Then $H$ cannot divide $D'$ formally: monic division would give divisibility after reduction, whereas $D'$ is nonzero at the actual root.

The branch $G[T]/H$ now fixes each $N_i'/D'$. If all equal the actual $z_i\in G$, the payload and the choice of $H$ specify a unique nonzero word with norm divisible by $p$. Otherwise guess one differing block. The nonzero resultant $\operatorname{Res}(H,N_i'-D'z_i)$ vanishes above $p$. Its absolute norm has polynomial bit length by the Sylvester determinant and the preceding degree and height bounds. This gives only polynomially many possible native primes per augmented payload.

For $r=o(\sqrt d)$ there are $2^{o(n)}$ pivot payloads even with the two extra blocks, by joint integer-ball counting with energy at most $3B$. Their prime union is $2^{o(n)}$, compared with $2^{n/4-o(n)}$ eligible primes. The same estimates give a strict entropy gap for all sufficiently small fixed multiples of $\sqrt d$. This proves the claimed lower bound for typical primes, uniformly over roots and even over a preselected $2^{o(n)}$ family of bit orderings. The argument applies to the integral chirp. For arbitrarily supplied prime-dependent masks the construction still runs, but this common number-field lift and its counting conclusion require separate justification. [Native prime count](SPLIT_PRIME_DESCENT.md)
