# A signed constant-weight code bound for the native split-prime search

For every native prime $2^{n/4}\le p<2^{1+n/4}$ and every admissible root, the squared minimum of its evaluation kernel satisfies $\mu\le .067310n$ for all sufficiently large powers of two $n$. The proof uses both harmonic indices of the signed constant-weight words in a syndrome bucket. Substituting the resulting cap into the complete two-level interval search gives at most $2^{(.140412+o(1))n}\operatorname{poly}(S,\lambda)$ gates and $2^{(.102803+o(1))n}\operatorname{poly}(S,\lambda)$ bits and qubits, at success probability at least $1-2^{-\lambda}$. The earlier spherical estimate gave $.067600n$. [Spherical cap and finite fallback](FINITE_HARMONIC_JOIN.md#energy-cap-for-every-input-prime)

## Finite compression on the signed alphabet

Let $X=\{x\in\{-1,0,1\}^n:|\operatorname{supp}x|=k\}$, $k\le n/2$. Put $t(x,y)=\langle x,y\rangle/k$. The symmetric association scheme $J_3(n,k)$ has orthogonal zonal kernels $Q_{ij}$, indexed by $i,j\ge0$, $i+j\le k$. Against a uniformly random second point their squared norms are $m_{ij}$, their common diagonal values are $m_{ij}$ and $Q_{00}=1$. These are positive multiples of the orthogonal projection matrices, hence positive semidefinite. A positive semidefinite invariant kernel has nonnegative coefficients in this basis. Write
$$
 m_{ij}=\binom ni\left[\binom{n-i}j-\binom{n-i}{j-1}\right],\qquad Q_{10}=nt .
$$
The last identity follows since, for $b$ common nonzero entries and $a$ opposite signs, $\langle x,y\rangle=b-2a$, the degree-one binary Krawtchouk polynomial on these entries. These identities are specializations of (3.10) and (3.11). [Bannai, Kurihara, Zhao and Zhu, §3.2](https://arxiv.org/html/2403.05169v1#S3.SS2)

For any box $\mathcal B$ of indices, compress entrywise multiplication by $t$ to its span in the orthonormal basis $Q_{ij}/\sqrt{m_{ij}}$. Its matrix is symmetric by the inner product identity $\langle tf,g\rangle=\langle f,tg\rangle$ and entrywise nonnegative by the Schur product theorem. If its top eigenvalue is at least $s+\epsilon$, then every code with distinct normalized inner products $\le s<1$ has size at most
$$
                  \frac{1-s}{\epsilon}\sum_{(i,j)\in\mathcal B}m_{ij}.             \tag{1}
$$
Indeed choose a top eigenkernel $g$ with nonnegative coefficients and unit squared norm. The full product $(t-s)g$ has the positive in-box part $(\lambda_{\rm top}-s)g$ and nonnegative out-of-box coefficients. Thus $F=(t-s)g^2$ is a positive semidefinite invariant kernel. Its constant coefficient is $\langle(t-s)g,g\rangle=\lambda_{\rm top}-s$. Its off-diagonal entries on the code are nonpositive and its diagonal is at most $(1-s)\sum_\mathcal Bm_{ij}$ by Cauchy–Schwarz. Summing the entries of $F$ on the code proves (1). Orthogonality gives the constant coefficient even when the box excludes the constant index.

Two kinds of undirected edges of the compressed matrix suffice. Their squared entries, starting at $(i,j)$, are
$$
 A_{ij}=\frac{(i+1)(k-i-j)^2(n-i-j+1)}
 {k^2(n-i-2j)(n-i-2j+1)}\quad\text{to }(i+1,j),
$$
$$
 D_{ij}=\frac{(i+1)j(n-k-j+1)^2}
 {k^2(n-i-2j+2)(n-i-2j+1)}\quad\text{to }(i+1,j-1).
$$
To get them, multiply each **forward** Krein coefficient in (4.5) by $\sqrt{m_{\rm destination}/m_{\rm source}}/n$ and square. The reverse entries follow by symmetry. [Bannai, Kurihara, Zhao and Zhu, equation (4.5)](https://arxiv.org/html/2403.05169v1#S4.E5)

Use $k=\lceil wn\rceil$ and a box of side $L$ starting at $I=\lfloor un\rfloor,J=\lfloor vn\rfloor$, with $L\to\infty$, $L/n\to0$, and $u,v>0$, $u+v<w<1/2$. The unit vector constant on the box gives a Rayleigh lower bound
$$
 2(1-1/L)\sqrt{\min A}+2(1-1/L)^2\sqrt{\min D}.
$$
There are $L(L-1)$ forward horizontal and $(L-1)^2$ forward diagonal edges. In particular the limit inferior is at least
$$
 \Lambda(w,u,v)=\frac{2\sqrt{u}}{w(1-u-2v)}
          \left[(w-u-v)\sqrt{1-u-v}+(1-w-v)\sqrt v\right].                 \tag{2}
$$
The box rank sum has exponential rate at most the ternary entropy $H(u,v,1-u-v)$. Consequently whenever
$$
       H_2(w)+w-\tfrac14 > H(u,v,1-u-v),\qquad 0<s<\Lambda(w,u,v),
$$
some two distinct words in the same syndrome bucket have normalized inner product greater than $s$ for all large $n$. Indeed the largest bucket has size at least $2^k\binom nk/p$, exceeding (1). Their difference has energy strictly less than $2k(1-s)$ and lies in the original lattice. This parameterized bound retains both signed-coordinate and support-overlap information.

## Certificate and paid witness recovery

Take $(w,u,v)=(.03604,.000665,.000130)$, $s=.06618$, $\epsilon=.000005$. The strict lower bounds in (2) and in the bucket rate are $.066205$ and $.009871$, respectively. The rank rate is less than $.009844$. Also $2w(1-s)<.067310$.

For a given $n$ choose $L=2^{\lfloor(\log_2 n)/3\rfloor}$, $i_+=I+L-1$, $j_+=J+L-1$. Check that the box is valid and $2i_++j_+,i_++2j_+<n$. In the positive numerators of $A,D$ bound each factor from below by its minimum over the box, and in the denominators use the maximum of each factor. Use these rational lower bounds in the displayed Rayleigh test at $s+\epsilon$. Upper-bound the rank sum by $L^2 2^{nH(i_+/n,j_+/n,1-(i_++j_+)/n)}$, using the multinomial bound and coordinatewise increase of the entropy there. Lower-bound the logarithmic bucket size by $k+nH_2(k/n)-\log_2(n+1)-n/4-1$. Check that it exceeds the logarithm of (1), and check $\lceil 2k(1-s)\rceil-1\le\lfloor .067310n\rfloor$. If a test fails use the existing native cap and search. The strict margins above ensure eventual success. All tests cost polynomially many bit operations. The certificate uses rational log enclosures and rounds square roots down. It exercises the fallback at $n=64$ and succeeds at $n=2^{50}$. [Reproduce the finite and asymptotic checks](../code/experiments/signed_johnson_join.py)

Use the cap before the two-level interval search. Its cost includes preparing the surviving records, sorting tables, coherent ranking and witness extraction. [Two-level interval search](NESTED_INTERVAL_JOIN.md) · [Rank and reporting circuits](QUANTILE_JOIN.md) For clarity, put $b=.067310$ and let
$$
 V=\log_2(1+2t+2t^4/(1-t^5))+[(B+\nu)/8+j]\log_2(1/t),
$$
where $B,\nu,j$ denote fractions of $n$ in this formula. For $j=.0017$, $t=1/106$ use $D=j+.9661 H_2(j/.9661)$ extra filter bits per dimension. Otherwise $j=D=0$, $t=1/116$. The bounds per dimension are $S'=\max(V/2,V-\nu/2-D)$ and $G'=\max(S',3V/2-\nu-D)$. At the three extreme cases of the existing proof the resulting upper bounds, rounded upwards, are

| $(B,\nu)$ | Padding $j$ | Gate exponent | Space exponent |
|---|---:|---:|---:|
| $(b,b)$ | $.0017$ | $.140412$ | $.098258$ |
| $(.064,.064)$ | $0$ | $.137585$ | $.102390$ |
| $(b,.85b)$ | $0$ | $.139901$ | $.102803$ |

The zero-coordinate and padding guards in the two-level proof hold at this smaller cap. The resources above use explicitly constructed tables and sorting networks and include the trials and the minimum-energy search. The existence argument supplies the cap, while the join supplies the actual shortest vector.

## Recovering a minimum from its coefficient residues

Let $U=O(n)$ be the certified native cap and choose an integer $m\ge2$ coprime to $p$. Suppose an input-computable menu contains the coefficient residue word of some global minimum modulo $m$. For each menu member take its centered integral representatives $s_i$ and write $f=s+mg$. The exact tests are
$$
       \sum_i(mg_i+s_i)^2\le U,\qquad
       \sigma(g)=-m^{-1}\sigma(s)\pmod p,\qquad s+mg\ne0 .
$$
The target residue for $g$ can be nonzero. For each $s$, a suffix table on the integer costs $(mg_i+s_i)^2$ counts all vectors through $U$ and permits their enumeration with polynomial delay. There are $O(nU)$ table entries and at most $1+2\sqrt U$ choices per transition. Counts have polynomial bit length. Check the actual prime equation and retain the least original energy. Under the stated coverage condition this gives an exact deterministic minimum. At the true threshold each residue has at most one valid word if $m\ge3$, since two such words would differ by $m$ times a nonzero original vector and have distance at most $2\sqrt\mu$.

The work per residue is uniform even when $s$ is dense. Set $R=U/m^2$. For any $0<t<1$ the number of candidates is at most
$$
 t^{-R}\prod_i\sum_{z\in\mathbb Z} t^{(z+s_i/m)^2}
       \le t^{-R}\Theta(t)^n,\qquad \Theta(t)=\sum_{z\in\mathbb Z}t^{z^2}.
$$
Indeed the periodized Gaussian has nonnegative Fourier coefficients, by the Gaussian Fourier transform, so every translate is bounded at zero shift. For $0<R\le n$ take $t=R/[4(n+R)]$. Then $\Theta(t)\le1+3t$ and the bound is $\exp[O(R\log(2+n/R))]$. This pays for reconstructing every candidate quotient vector $g$ as well as its verification.

One menu requiring no supplied residue comes from ordinary finite recurrences on the ordered coefficient stream. Fix $1\le h\le n$. Try all $h$ recurrence coefficients and all $h$ initial values modulo $m$. Allow at most $j$ later positions where the recurrence has an arbitrary nonzero additive error, then continue with the actual corrected values. The number of descriptions is at most
$$
             m^{2h}\sum_{e=0}^j\binom{n-h}{e}(m-1)^e .
$$
Multiplying this count by the bound per residue and polynomial bit costs computes the least energy over all such descriptions. It recovers a global minimum whenever one minimum obeys some tried recurrence. For $m\to\infty$, $h\log m=o(n)$ and $j\log(enm/j)=o(n)$ the total cost is $\exp(o(n))\operatorname{poly}(S)$, with zero contribution from $j=0$. For $m=\operatorname{poly}(n)$ and $h+j+U/m^2=O(\log^*n)$ it is $n^{O(\log^*n)}\operatorname{poly}(S)$. These conditions concern one coefficient stream and permit dense residues and unknown recurrence parameters. The whole-module repeated-root transfer and the complementary block-support search have different coverage conditions. [Repeated-root transfer](RAMIFIED_BLOCK_TRANSFER.md) · [Block-support search](BLOCK_SUPPORT_SEARCH.md)

The recurrence can also use the native prime during construction. Compute the base-$m$ digit planes of the least residues of $\omega^i\bmod p$. For $d_p=\lceil\log_m p\rceil$, try a subset of $k$ of these $d_p$ sequences and add their common modular linear combination to the recurrence at each position after its initial state. The extra factor is at most $\binom{d_p}{k}m^k$, including the unknown coefficients. Any specified polynomial-size feature dictionary computed from the prime can be used in this step. The same exact decoder applies with this factor charged, giving the target time above when $k=O(\log^* n)$. Coverage of a minimum by one of the resulting forced recurrences is the hypothesis for this version.

For a prime-independent menu there is a restriction on this promise. If the menu and the integer cap are fixed across the native prime interval, all its enumerated original words form a single list. A nonzero word through $U=O(n)$ has norm of absolute value at most $U^{n/2}$ and thus vanishes at a primitive root for only $O(\log n)$ primes in that interval. A quasipolynomial entire list covers an exponentially small fraction of those primes. For a menu computed from the actual prime, coverage requires a separate argument. [Norm divisibility and split-prime count](RAMIFIED_BLOCK_TRANSFER.md)

### Sparse parity at modulus two

Suppose a global minimum has at most $t$ odd coefficients. Try the $\sum_{\nu\le t}2^\nu\binom n\nu$ signed unit masks of this weight, sequentially. For the mask $s$ matching the signs on the odd positions of a minimum $f$, the integral $g=(f-s)/2$ satisfies
$$
        q(g)=\frac{q(f)+\nu-2\sum_{i\in\operatorname{supp}s}|f_i|}{4}
             \le\frac{q(f)-\nu}{4}.
$$
Scan original thresholds $B\le U$ in increasing order. For each mask with $\nu\le B$, try each quotient energy and odd-coordinate count through $(B-\nu)/4$ in the unpadded two-level interval search for $g$, with prescribed target $c=-\sigma(s)/2$. Test $g=0$ directly. In the root join $g=g_1+g_2$, translate the second key to $A(c-\sigma(g_2))+u$. The corresponding child difference intervals acquire the same known offset. Independent shifts, lengths and pair-count bounds are preserved. Check the actual $s+2g$ for nonzero energy at most $B$ and the original equation. The proof of survival uses the parity splits of this particular $g$. At $B\le\mu$ all required intermediate fiber bounds hold since distinct same-label words have squared separation at least $\mu$, greater than the entire reduced cap. The original abort caps bound work for wrong masks and subsequent thresholds. Small reduced budgets are exhausted directly as in the full join.

For $t=o(n)$ the mask count is $2^{o(n)}$. Use the resource formula above with no padding, $1/t_{\rm radix}=476$, and reduced energy and odd count at most $.067310/4$. Both exponents are largest when the two parameters reach that cap. This gives $2^{(.048376+o(1))n}\operatorname{poly}(S,\lambda)$ gates and $2^{(.035055+o(1))n}\operatorname{poly}(S,\lambda)$ space. A miss at the first feasible original threshold has probability at most $2^{-\lambda}$ using the prescribed trial repetitions on the correct mask. The argument returns an actual minimum under the sparse-parity hypothesis, including when $g$ has a nonzero syndrome.
