# Finite harmonic bounds for the native exact shortest-vector join

Let $n$ be a power of two, $2^{n/4}\le p<2^{n/4+1}$ a prime, and $\omega$ of order $2n$ modulo $p$. For every such input the algorithm returns a shortest nonzero vector in
$$
 I=\{f\in\mathbb Z^n:\sigma(f)=\sum_{j<n}f_j\omega^j=0\bmod p\}
$$
with probability at least $1-2^{-\lambda}$. Its cost is $2^{(.15070+o(1))n}\operatorname{poly}(S,\lambda)$ gates and $2^{(.12462+o(1))n}\operatorname{poly}(S,\lambda)$ bits and qubits, where $S$ is input bit length. List construction, data movement, and final witness extraction use the QRAM-free [quantile join](QUANTILE_JOIN.md).

A finite spherical-code bound lowers both the search energy cap and the number of records that can share a key. Extra decompositions of a minimum then allow the intermediate modular filter to accept a smaller interval.

## The finite spherical bound

On the unit sphere in $\mathbb R^D$, normalize the zonal Gegenbauer polynomials by $P_i(1)=1$. Write $h_i=\dim{\cal H}_i$, the dimension of degree-$i$ spherical harmonics. Orthogonality gives $\|P_i\|_2^2=1/h_i$. For $D\ge3$,
$$
 tP_i=a_iP_{i+1}+b_iP_{i-1},\qquad
 a_i=(D-2+i)/(D-2+2i),\quad b_i=i/(D-2+2i).
$$
Compress multiplication by $t$ to degrees $0,\ldots,d$. Its top eigenvalue $\lambda_d$ has an eigenpolynomial $g$ with positive coefficients by tridiagonal Perron–Frobenius. If $\lambda_d\ge s+\epsilon$, the polynomial $F(t)=(t-s)g(t)^2$ has nonnegative Gegenbauer coefficients. In fact $(t-s)g=(\lambda_d-s)g+cP_{d+1}$ with $c>0$, and products of nonnegative-coefficient zonal kernels remain such kernels by the addition formula and Schur product theorem. The constant coefficient of $F$ is $(\lambda_d-s)\|g\|_2^2$. For a code with pairwise inner products $\le s$, summing $F$ over pairs bounds its size by $F(1)/[(\lambda_d-s)\|g\|_2^2]$. Cauchy–Schwarz proves the finite bound
$$
 A(D,s)\le (1-s)\epsilon^{-1}\sum_{i=0}^{d}h_i.
$$
This is the spherical linear programming method underlying the Kabatianskii–Levenshtein bound. [Cohn–Zhao, §2](https://arxiv.org/abs/1212.5966)

All cutoffs can be certified with integer arithmetic. With $w=\lfloor\sqrt d\rfloor\ge2$, test whether
$$
 2(1-1/w)\min_{d-w+1\le i<d}\sqrt{a_i b_{i+1}}\ge s+\epsilon .
$$
The left side bounds $\lambda_d$ from below by using a vector equal to 1 on the last $w$ coordinates of the orthonormal Jacobi matrix. Square each comparison. The harmonic-dimension sum is at most $2{D+d\choose d}$, by the difference-of-binomials formula for $h_i$. For $d=\lceil\rho D\rceil$, the lower bound on the eigenvalue converges to $2\sqrt{\rho(1+\rho)}/(1+2\rho)$, and the dimension-sum rate is at most $u(\rho)=(1+\rho)\log_2(1+\rho)-\rho\log_2\rho$.

## Energy cap for every input prime

Use signed weight-$r$ words with $r=\lceil .035073n\rceil$. One syndrome bucket has at least $2^r{n\choose r}/p$ words. At $s=.0363,\rho=.00033,\epsilon=.00001$ the limiting eigenvalue lower bound exceeds .036313, while $u(\rho)<.004293$. The bucket rate $H_2(.035073)+.035073-1/4$ exceeds .004299. After normalization to the unit sphere, two distinct words in this bucket have inner product greater than $s$. Their difference is a nonzero ideal vector of energy less than $2r(1-s)$, giving $\mu\le .0675997002n+O(1)$. Compute the finite code bound and compare it with the explicit bucket lower bound. A successful comparison certifies the energy cap before the witness search. A failed comparison selects the original guaranteed cap. Set the integer cap to $U'=\lceil 2r(1-s)\rceil-1$. Before restricting the padded thresholds also test $U'\le\lfloor .067600n\rfloor$ and use the original fallback if it fails. This extra check passes for all large $n$. Write $b=.067600$.

## Canceling pairs for the exact witness search

Use the original quantile search up to $B=.067n$. For higher integer thresholds $B\le bn$, take $\ell=\lfloor .0004n\rfloor$. At the true minimum $f$, with $\nu$ odd coordinates, use the existing independent floor/ceiling split at odd coordinates, exact halving elsewhere. In addition choose $\ell$ zero coordinates of $f$ and place $+1,-1$ on the two sides there, in either order. There are at least $n-\lfloor B\rfloor$ zero coordinates. Define $D_{\rm pad}=2^\ell{n-\lfloor B\rfloor\choose\ell}$. At least $2^{\nu-1}D_{\rm pad}$ distinct representations $f=g+h$ satisfy both side bounds
$$
 q(g),q(h)\le Q=(B+\nu)/4+\ell+\lceil\sqrt B\rceil .
$$
This holds for every padding choice since each side acquires exactly $\ell$ energy. All these $g$'s have squared distance $\nu/4+\ell$ from $f/2$. Distinct $g$'s with the same syndrome have squared distance $\ge B=\mu$. The pairwise squared-distance identity bounds the multiplicity in a fiber by $1/(1-2(\nu/4+\ell)/B)$, which is below 3 here. Thus merging equal syndromes costs at most a factor 2.

The [heavy-coordinate guesses and cyclic halves](REPRESENTATION_JOIN.md) still give $K=2^{o(n)}$ patterns. Use $M=\max(1,\lfloor 2^\nu D_{\rm pad}/(64K)\rfloor)$, computable by integer arithmetic. For large $n$, $M\le p/2$, since $\nu/n\le b$ and the padding entropy is less than .006. The pattern and affine-filter survival proof applies with the preceding multiplicity bound. Retain full energy and key checks. For $t=1/56$ the maximal half-list cost satisfies
$$
 n^{-1}\log_2 l\le \ell_L=\tfrac12\log_2\Theta(t)+
 ((B+\nu)/(8n)+\ell/(2n))\log_2(1/t)+o(1).
$$

For any tested $B\le\mu$, lift each full-syndrome fiber in the radius-$\sqrt Q$ ball to the sphere in $\mathbb R^{n+1}$ of that radius by an extra coordinate $\sqrt{Q-\|g\|^2}$. Its normalized maximum pairwise inner product is at most $1-B/(2Q)\le .011800+o(1)$ throughout the padded range. Apply the finite bound at $s=.0119,\rho=.0000355,\epsilon=.00001$. The limiting eigenvalue bound exceeds .011915, while $u(\rho)<.000576$. Hence $F\le 2^{.000577n}$ for large $n$. Verify the finite bound before invoking that cap. Use the original unpadded search if any parameter check fails. All these fallbacks occur in finitely many dimensions.

Set $L=\max(l,F^2)$ for each nonempty pattern and give each rank chunk $c=\lceil L/F\rceil$ consecutive records. The padded interval test reports complete groups at its endpoint keys, hence at most $c+4F=O(L/F)$ records. Each record has at most $F$ opposite partners through the first feasible threshold. Batched lookup, explicit pair checks, and uncomputation therefore cost $O(L)\operatorname{poly}(S)$ gates and space per predicate. Enforce these caps even at later thresholds. The initial combined record count is $O(1+l^2/M)$, so there are $O(1+LF/M)$ chunks. Grover search and actual witness extraction now use
$$
2^{o(n)}\max\{L,L^{3/2}\sqrt{F/M}\}\operatorname{poly}(S,\lambda)
$$
gates and $2^{o(n)}L\operatorname{poly}(S,\lambda)$ space. This uses the same QRAM-free rank and reporting circuits, with the new chunk size. [Quantile predicate](QUANTILE_JOIN.md)

For $B\le .067n$, the old bound gives work exponent below .15038. Above this cutoff, write $h=.0004$. The extra filter rate above $\nu/n$ is at least
$$
 m_{\rm pad}=h+(1-b)H_2(h/(1-b))>.00545164.
$$
The exponent of $l^{3/2}/\sqrt M$ increases with $\nu$ since $3\log_2(56)/16>1/2$. Setting $\nu=B$ gives an increasing function of $B$. Bound both by $bn$. With $\Theta(1/56)\le15971224611/15420489700$, this gives $\ell_L<.124619$. The work exponent is at most
$$
 \max\{\ell_L,(3\ell_L-b-m_{\rm pad}+.000577)/2\}<.15070,
$$
and the space exponent is below .12462. These bounds also cover patterns where $F^2$ sets $L$, since twice the fiber rate is less than .00116. Repeating the affine-filter trials and search gives failure probability at most $2^{-\lambda}$. An incorrect minimum requires missing the first feasible threshold. The exponential half-list generation and searching costs remain present on the hard native family.

## Reproducing the bounds

Run `python3 experiments/finite_harmonic_join.py`. The certificate uses rational arithmetic to enclose the logarithms in the two harmonic bounds, the signed-word bucket size, and the final time and space exponents. It also tests the finite Jacobi-band inequalities and both finite fallbacks at one large reference dimension. The existing [rank-chunk replay](../code/experiments/quantile_join.py) checks the underlying witness predicate.
