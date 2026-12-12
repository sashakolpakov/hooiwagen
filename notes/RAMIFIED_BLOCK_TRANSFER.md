# Exact coefficient SVP with a residual finite-group constraint

Let \(R_n=\mathbb Z[X]/(X^n+1)\) for a power of two \(n\), and let \(\Lambda\subseteq R_n^r\) be a full submodule with ordinary squared coefficient length. The input is its integer basis of bit length \(S\). Our earlier reduction constructs such an instance from any integral invariant metric. Every shortest vector of the resulting coefficient instance decodes to a shortest vector in the input metric. The parameters below are measured on the coefficient instance. [Coefficient reduction](COEFFICIENT_REDUCTION.md)

**Theorem.** For each divisor \(m\) of \(n\), compute an integer \(\Delta_m\) as below and put \(d=n/m\). A deterministic classical algorithm finds an actual shortest vector in time

\[
  d\,4^{O(r)}\,\Delta_m^4\,2^{O(rm)}\operatorname{poly}(S).
  \tag{1}
\]

It requires no threshold, shortest vector, module generator, or prime ideal factorization as auxiliary input. In particular \(m=\operatorname{polylog}(S)\) and \(\log(2\Delta_m)=\operatorname{polylog}(S)\) suffice for quasipolynomial total time at fixed \(r\). All divisors may be tried by interleaving their computations, at a factor \(1+\log_2 n\) in work. The same transfer computes exact closest points for rational coefficient targets.

## Separating two kinds of gluing

Write \(\pi_n=1-X\). Factor the largest common power \(2^{h_a}\) from the coefficients of row \(a\) of the input generators. Use the resulting full integral module \(L\), with row weights \(4^{h_a}\) in the objective. In each row let \(s_a\) be the largest integer such that every row entry of \(L\) lies in \(\pi_n^{s_a}R_n\). Then \(0\le s_a<n\), since \(\pi_n^n R_n=2R_n\). The equality follows from total ramification of two, or the factorization of \(2\) into the \(n\) conjugates of \(1-X\), each an associate. The \(s_a\) can be computed by divisibility tests on polynomials modulo \(2\).

Set \(Y=X^d\). Write \(x\in L\) uniquely as \(\sum_{i<d}X^i y_i(Y)\) with \(y_i\in R_m^r\). The \(d\) projections of \(L\) are the same \(R_m\)-module \(P\), since scalar rotation permutes them with a unit at the wrap. Define

\[
 D=\bigoplus_{i<d}X^i P,\qquad
 E=D\cap\bigoplus_{a=1}^r\pi_n^{s_a}R_n,\qquad
 2D\subseteq E,\quad L\subseteq E,\qquad \Delta_m=[E:L].
 \tag{2}
\]

All intersections, indices and maps here are computable by integer linear algebra. The index measures what is left after independent blocks and row divisibility have both been imposed. The inclusion \(2D\subset E\) permits additive syndrome tests evaluated separately in the blocks. Take the nontrivial invariant factors \(e_j\) of \(E/L\), and integral linear lifts \(\ell_j:E\to\mathbb Z\) of its Smith coordinates modulo \(e_j\). Extend each \(\ell_j\) rationally to the common span. Then

\[
 \Psi:D\longrightarrow H=\bigoplus_j\mathbb Z/(2e_j),\qquad
 z\longmapsto(2\ell_j(z)\bmod 2e_j)_j
 \tag{3}
\]

is well-defined, \(E\cap\ker\Psi=L\), and \(|H|\le\Delta_m^2\). For odd \(\Delta_m\) use \(z\mapsto [2z]\in E/L\), with \(|H|=\Delta_m\). In ring rank one \(\Delta_m\) is always odd. Indeed \(L\) is an ideal with exact dyadic valuation \(s_1\). The index \([\pi_n^{s_1}R_n:L]\) is odd and divisible by \([E:L]\). Hence the factor \(\Delta_m^4\) in (1) improves to \(\Delta_m^2\) at rank one. The block label at position \(i\) is \(\Psi(X^i y_i)\). Testing just \(\Psi(y_i)\) at every position would discard the scalar action on the syndrome.

## The binary constraints

In \(R_n/2\) put \(T=1+X\) and \(u=1+Y=T^d\). Expand row \(a\) of the reduction of a block as \(y_{i,a}(1+u)=\sum_{j<m}c_{iaj}u^j\). The full row modulo two becomes

\[
           \sum_{j<m}T^{dj}\sum_{i<d} c_{iaj}(1+T)^i.             \tag{4}
\]

The inner polynomial has degree less than \(d\). Thus the segments in (4) have disjoint coefficient positions. Write \(s_a=d b_a+k_a,\ 0\le k_a<d\). The condition \(T^{s_a}\mid x_a\) is exactly

* \(c_{iaj}=0\) for every \(i\) and \(j<b_a\), by invertibility of the basis \((1+T)^i\);
* the binary word \((c_{ia b_a})_{i<d}\) is in the repeated-root code \(C_{k_a}^{(d)}\), consisting of words whose polynomial in the ordinary position basis is divisible by \((1+X)^{k_a}\).

Reduction modulo two is sufficient because \(2R_n\subseteq\pi_n^{s_a}R_n\). The energy is computed in the original coefficient coordinates. Expansion in \(u\) is only for the parity tests.

## The algorithm

For each block \(i\) tabulate a minimum \(w_i(v,g,\nu)\), where \(v\in\mathbb F_2^r\) specifies its \(r\) selected bits \(c_{ia b_a}\), \(g=\Psi(X^iy_i)\in H\), and \(\nu=[y_i\ne0]\). Impose the lower zero coefficients, require \(y_i\in P\), and minimize its weighted coefficient energy. HNF solves the linear congruences in the \(rm\) integer coordinates of \(P\), giving an affine lattice \(y+C\) or an empty entry. The row weights are the squares of the integers \(2^{h_a}\), so diagonal scaling gives an ordinary Euclidean problem with integer basis. For \(\nu=0\), test the zero block directly. For \(\nu=1\), an affine lattice excluding zero needs one exact closest-vector call with target \(-y\) in \(C\). An affine lattice containing zero equals \(C\) and needs one exact shortest-vector call. For rational-target CVP omit the flag and translate the target by the affine offset. Clearing rational denominators scales all distances by a known factor. The Micciancio–Voulgaris algorithm returns an exact witness in \(2^{O(rm)}\operatorname{poly}(S)\) time per entry. All HNF data, targets and minimizing costs have polynomial bit length. For the last assertion a given affine representative, or a kernel basis vector for nonzero SVP, bounds the cost. [Micciancio–Voulgaris](https://epubs.siam.org/doi/10.1137/100811970)

For a word of length \(2h\) split into its first and last \(h\) positions, denoted \(a,b\). In characteristic two

\[
 a+X^h b=(a+b)+(1+X)^h b .
\]

For \(k<h\), admissibility is equivalent to \(a+b\in C_k^{(h)}\); for \(k\ge h\), it is equivalent to \(a=b\in C_{k-h}^{(h)}\), because \(\deg(a+b)<h\). Apply this independently to the \(r\) rows. In a paired position combine \(v_0,v_1\) into \(z\) by

\[
 z_a=v_{0a}+v_{1a}\quad (k_a<h),\qquad
 z_a=v_{0a}=v_{1a}\quad(k_a\ge h).
\]

For each compatible pair minimize \(w_i(v_0,g_0,\nu_0)+w_{i+h}(v_1,g_1,\nu_1)\) into entry \((z,g_0+g_1,\nu_0\lor\nu_1)\). The resulting single length-\(h\) problem has row cutoffs \(k_a\bmod h\). At length one minimize over its bit vector, taking total syndrome zero and nonzero flag one for SVP. Store minimizing splits and trace them back to the original block witnesses. The code identities prove by induction that this process minimizes over exactly (2) with syndrome zero. Formula (3) then proves equality with the original optimization problem.

There are fewer than \(d\) pair merges and at most \(4^r|H|^2\) bit/syndrome pairs per merge, up to a constant for flags. There are at most \(2^{r+1}|H|\) local entries per site. The total time is at most
\[
 d\left(2^r|H|\,2^{O(rm)}+4^r |H|^2\right)\operatorname{poly}(S),
\]
which implies (1). For example the rank-one input \(\pi_n^s J R_n\), with \(0\le s<n\) and \(J\) an odd ideal from \(R_m\), has \(\Delta_m=1\). Here \(P\subseteq J\), and \(D\cap\pi_n^s R_n\subseteq (J R_n)\cap\pi_n^s R_n=\pi_n^s J R_n\). The reverse inclusion follows from (2). The full ideal index can be exponentially large.

### Exact restriction to one block when \(\Delta_m=1\)

For SVP take \(m\ge2\) and let \(C=L\cap R_m^r\) be the shortening to the block at position zero. If \(\Delta_m=1\), then
\[
                     \mu(L)=\mu(C).
\]
Indeed the lower zero coefficients in (4) imply that row \(a\) of every block in \(P\) is divisible by \(\pi_m^{b_a}\), with \(\pi_m=1-Y\). Since \(\pi_m R_n=\pi_n^d R_n\), multiplying a block by \(\pi_m\) enforces valuation at least \(d(b_a+1)>s_a\) in every row. This proves \(\pi_mP\subseteq E\cap R_m^r=C\). The scalar \(1+Y^{m/2}\) belongs to \(\pi_m R_m\), and multiplication by it doubles squared coefficient length in every row. Thus \(\mu(C)\le2\mu(P)\), including for the row-weighted objective. Explicitly, from any vector with at least two nonzero blocks choose a nonzero block \(y\) of least energy. Then \((1+Y^{m/2})y\in C\) has energy \(2q(y)\le q(x)\). A vector with exactly one nonzero block rotates into \(C\) at equal energy. Since \(C\subseteq L\), a minimum of \(C\) attains the minimum in \(L\).

Computing \(C\) by integer linear algebra and solving just this one lower-degree SVP takes \(2^{O(rm)}\operatorname{poly}(S)\) time. The proof allows any ring rank and nonfree modules. The same single-block conclusion holds whenever the independently computable inequality \(\mu(C)\le2\mu(P)\) holds, at any residual index.

## Growing determinant ratios

For a family on which (1) applies while the earlier projected table is exponentially wide, let \(n\) grow through powers of two, \(m=2\), \(s=\lfloor n/3\rfloor\), and choose \(1\le t\le(\log n)^A\) for a fixed \(A\), with \(t<n\). Take a prime \(p\equiv1\bmod 2n\) of polynomial size in \(n\) and \(\omega\in\mathbb F_p\) of order \(2n\). Such primes exist by Linnik's theorem and can be found in polynomial time here by scanning and trial division. An element of the required order can likewise be found by scanning \(\mathbb F_p\). Set

\[
 A_t=\{f\in R_n:f(\omega^{1+2j})=0\bmod p,\ 0\le j<t\},\quad
 a=2^n,\quad i=X^{n/2},\qquad
 L=(a+i)\pi_n^s A_t .                                          \tag{5}
\]

The evaluations are well-defined and independent, so \([R_n:A_t]=p^t\). If a nonzero coefficient vector modulo \(p\) has support \(\ell\le t\), its first \(\ell\) checks form a nonsingular Vandermonde matrix on its support, multiplied by nonzero column scalars. Hence every nonzero point of \(A_t\) has squared length at least \(\min(t+1,p^2)=t+1\), including those divisible by \(p\). Multiplication by \(a+i\) scales squared length by \(a^2+1\). With \(g(L)=(\det G_L)^{1/n}\) we conclude

\[
 \frac{\mu(L)}{g(L)}
    \ \ge\ \frac{t+1}{2^{2s/n}p^{2t/n}}=\Omega(t).                \tag{6}
\]

The row valuation in (5) is exactly \(s\), since \(A_t\) has odd index and \(a+i\) has odd norm. The common block projection lies in \((a+i)R_2\). Therefore \(E\subseteq(a+i)R_n\cap\pi_n^sR_n=(a+i)\pi_n^sR_n\) and \(\Delta_2\le p^t\). Formula (1) computes the unknown exact minimum in \(n^{O(t)}\operatorname{poly}(S)\). Taking \(t=\lceil\log^*n\rceil\) gives an \(n^{O(\log^*n)}\operatorname{poly}(S)\) algorithm on a family with unbounded ratio. Taking \(t=\lceil\log n\rceil\) gives quasipolynomial time. The bit length of an integer basis is polynomial in \(n\). [Least-prime bound](https://arxiv.org/abs/0906.2749)

In the earlier coefficient tree a one-coordinate projection contains \(2p\mathbb Z\), since \(2p(a+i)R_n\subset L\) and the corresponding projection of \((a+i)R_n\) is all \(\mathbb Z\). A one-coordinate shortening is contained in \((a^2+1)\mathbb Z\), by multiplication by \((a-i)/(a^2+1)\). The multiples of \(2p\) between \(0\) and \(a\) thus give distinct active labels at the true squared minimum. Their number is at least \(1+\lfloor a/(2p)\rfloor\). This separates the two costs on the presented coefficient chart. A solver given the similarity \(a+i\) can also remove it, which preserves the growing ratio in (6). [Earlier table parameter](COEFFICIENT_TREE.md)

## The remaining large quotient

There is an intrinsic restriction on this particular computation at rank one. Work after the common power-of-two scaling. Take a shortest block vector \(v\in P\), and let \(k=1+\lfloor\log_2\Delta_m\rfloor\). If \(d\ge k\), put \(2v\) into each of \(k\) different positions, obtaining orthogonal vectors of \(E\). Their \(2^k\) subset sums collide in \(E/L\), yielding a nonzero point of \(L\) of squared length at most \(4k\mu(P)\). Since \(g(L)\ge g(P)\) and the elementary Minkowski bound gives \(\mu(P)\le m\,g(P)\), we have \(\mu(L)/g(L)\le4mk\). If \(d<k\), the ordinary dimension bound gives \(\mu(L)/g(L)\le n=md\). Thus a family with \(\mu(L)/g(L)\ge c n\), \(c>0\) fixed, necessarily has \(\log_2\Delta_m\ge cd/4-1\).

One can also count the distinct labels at low energy. Put a copy of \(2v\) in each position of a subset of the \(d\) blocks. Two subsets with the same \(E/L\) label must have symmetric difference of size at least \(\mu(L)/(4\mu(P))\). Hence all subsets of size at most \(j\) with \(8j\mu(P)<\mu(L)\) have different labels. If \(\mu(L)/g(L)\ge c n\), one may take \(j=\lfloor cd/16\rfloor\). Already the labels represented at this restricted energy have cardinality \(\sum_{i=0}^j\binom di\).

The unresolved operation for dense inputs is enforcing the exact additive syndrome in (3) with its local energy costs when this quotient is exponentially large in the number of blocks. The collision argument concerns the explicit table size in this algorithm. It supplies no lower bound for other ways of enforcing the syndrome. [Dense rank-one families](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)

### A single congruence with linear minimum

Put \(Q=2^{n/4}\) for sufficiently large dyadic \(n\). Choose a prime \(p\) uniformly among those in \([Q,2Q)\) congruent to \(1\bmod 2n\). For any \(\omega\in\mathbb F_p\) of order \(2n\) take the rank-one ideal

\[
 I_\omega=\{f\in R_n:f(\omega)=0\bmod p\}.
\]

With probability \(1-O(n^2\log n\,2^{-n/16})\) over \(p\), **every** such \(\omega\) satisfies

\[
          n/64<\mu(I_\omega)\le n/4+1,\qquad
          g(I_\omega)=p^{2/n}<3/2,\qquad
          \Delta_m=p\quad(m\mid n,\ m<n).                         \tag{7}
\]

To prove the lower bound, the number of coefficient vectors with squared length at most \(n/64\) is at most

\[
 64^{n/64}\left(\sum_{j\in\mathbb Z}64^{-j^2}\right)^n
 \le \left[2^{3/32}(65/63)\right]^n \le 2^{3n/16}.
\]

For each nonzero such \(f\), irreducibility gives \(N(f)\ne0\). Parseval in the power basis and AM–GM give \(|N(f)|\le q(f)^{n/2}\). Thus \(N(f)\) has \(O(\log n)\) prime divisors of size at least \(Q\). If \(f\) vanishes at any primitive root modulo \(p\), then \(p\mid N(f)\). Taking the union over all \(f\) excludes at most \(O(2^{3n/16}\log n)\) primes. The Siegel–Walfisz theorem supplies \(\gg Q/n^2\) primes in the progression and interval, since \(2n=O(\log Q)\). This proves the probability estimate. Uniform rejection of candidates in the progression with a primality test takes \(O(n)\) trials in expectation. Raising a uniform element of \(\mathbb F_p^\times\) to \((p-1)/(2n)\) produces an element of order \(2n\) with probability \(1/2\). Density here is a statement about that sampling distribution. [Siegel–Walfisz theorem and proof, Chapter 12](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

The \(2^{n/4+1}>p\) binary vectors supported on the first \(n/4+1\) coefficient positions give a collision of evaluations. Their nonzero difference proves the upper bound in (7). Evaluation is onto, so the index is \(p\) and \(g=p^{2/n}\). At each proper block size, any proposed block can be extended by using a constant in a second block to correct its evaluation. Thus \(P=R_m\). Odd index gives \(s_1=0\), whence \(E=R_n\) and \(\Delta_m=p\). The basis consisting of \(p\) and \(X^j-(\omega^j\bmod p)\) for \(1\le j<n\) has polynomial bit length. The dual contains \(\mathbb Z^n\), so \(\mu(I_\omega^*)/g(I_\omega^*)\le p^{2/n}<3/2\). Consequently even the exact dual minimum lies in the range of the earlier binary-form solver, after integral rescaling. [Binary-form descent](BINARY_FORM_DESCENT.md)

The same primes give solvable families with larger determinant ratios when the odd ideal comes from a subfield. Choose a power of two \(m\mid n\), use (7) at degree \(m\) to choose an odd ideal \(J\subset R_m\) with \(\mu(J)/g(J)=\Omega(m)\), and take \(L=\pi_n^s J R_n\) for any \(0\le s<n\). Its dyadic valuation is \(s\), and (2) gives \(\Delta_m=1\). The orthogonal coefficient decomposition of \(J R_n\) gives \(\mu(J R_n)=\mu(J)\) and \(g(J R_n)=g(J)\). Hence
\[
   \frac{\mu(L)}{g(L)}\ge\frac{\mu(J)}{2^{2s/n}g(J)}=\Omega(m).
\]
The one-block theorem recovers an exact minimizer from the integer basis of \(L\). Choosing \(m\) within a factor of two of \(\log n\) gives deterministic polynomial time on inputs of ratio \(\Omega(\log n)\). Choosing \(m\asymp\log n\,\log^* n\) gives \(n^{O(\log^* n)}\) total time on polynomial-bit inputs of ratio \(\Omega(\log n\,\log^* n)\). The examples can also be constructed deterministically within these bounds. Scan the degree-\(m\) prime interval, find a primitive root of order \(2m\) for each qualifying prime and compute \(\mu(J)\) by exact SVP in dimension \(m\). Stop when \(\mu(J)>m/64\). Equation (7) guarantees success for all sufficiently large \(m\), and even scanning the whole interval costs \(2^{O(m)}\operatorname{poly}(n)\) including the checks. The solver only needs the basis of \(L\).

Taking \(s\) odd makes these lattices indecomposable as ordinary integral lattices. Indeed their covolume \(2^s p^{n/m}\) is an integer with odd 2-adic valuation. In a rank-one cyclotomic lattice, scalar rotation permutes the finest orthogonal indecomposable summands transitively by rational irreducibility. Their number \(e\) divides \(n\), since \(-1\) fixes each summand. If \(1<e<n\), the quarter turn \(X^{n/2}\) preserves every summand. Each is then free over \(\mathbb Z[i]\), and the integral inner product and quarter turn give a Gaussian integral Hermitian Gram matrix. Its positive determinant equals the summand's real covolume, an integer. The \(e\) summands are isometric and \(e\) is even, making the full covolume a square. If \(e=n\), all summands have the same integral squared basis length \(h\), and the covolume is \(h^{n/2}\), also a square for \(n\ge4\). Both possibilities contradict the odd valuation. Thus here scalar restriction finds a shortest vector in a proper block even when orthogonal decomposition has only one summand. [Orthogonal decomposition and the scalar action](INDECOMPOSABLE_REDUCTION.md)

There is also an equivalent target that omits \(\omega\). Minimize \(q(f)\) over nonzero \(f\) of degree less than \(n\) with \(p\mid\operatorname{Res}(X^n+1,f)\). The polynomial \(X^n+1\) splits into distinct linear factors modulo \(p\), so a minimizing \(f\) vanishes at \(\omega^j\) for some odd \(j\). Testing these \(n\) roots and returning \(f(X^j)\bmod(X^n+1)\) yields a minimizer in the prescribed ideal. Substitution is a signed permutation of coefficients. This removes root selection from the search. Constructing the minimum-length relation in quasipolynomial time for (7) remains open.

## Verification

Lean checks the characteristic-two splitting identity, the divisibility equivalences on both sides of the midpoint, and the additive energy inequality and attaining-witness argument for restriction to one block. The dyadic ideal inclusion and running-time bounds are proved above. The Python replay implements the joint finite-table minimization and witness recovery. It compares 120 finite instances with exhaustive search and verifies a rank-two degree-four minimum of \(6\) by enumerating its complete integer ball. On a degree-eight example from an index-17 ideal in degree four, the full and one-block minima agree at all eight ramified exponents. In order they are \(5,6,6,10,10,12,12,20\). [Lean lemmas](../formalization/RamifiedBlockTransfer.lean) · [Exact replay](../code/experiments/ramified_block_transfer.py)
