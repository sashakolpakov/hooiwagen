# Exact dyadic SVP with one split-prime syndrome

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), and \(K=\mathbb Q(\zeta_{2n})\). We write \(x(\omega)\) for evaluation of the power-basis representative of \(x\in R\) at a primitive \(2n\)-th root in \(\mathbb F_p\). The squared coefficient norm \(q(x)\) is the sum of the squares of all integer coefficients in all components.

**Theorem.** At fixed \(R\)-rank \(r\), exact shortest-vector search with an arbitrary integral invariant Gram matrix and a given scalar action reduces to one instance
\[
 \min_{\substack{0\ne y\in R^{2r}\\
                  \sum_{\ell=1}^{2r} c_\ell y_\ell(\omega)=0\text{ in }\mathbb F_p}}
                 q(y).
\]
The conductor is unchanged, \(p\equiv1\bmod 2n\) is prime, and the kernel has index exactly \(p\) in the cubic lattice \(\mathbb Z^{2rn}\). The integer parity-check row consists of \(2r\) scalar multiples of \((1,\omega,\ldots,\omega^{n-1})\) modulo \(p\). Each multiplier is nonzero. The reduction produces a polynomial-bit instance in expected polynomial time and decodes every output minimizer. It accommodates nonfree input modules. For input rank one it gives two strings with an invertible scalar relating their evaluations.

A solver with bit complexity \(\operatorname{poly}(S)n^{\mathrm{poly}(r)\log n}\) on this family would give the same type of bound for the original problem. The converse follows by taking the displayed kernel with its given signed shift as an input module. This identifies a special case that still requires an exact SVP algorithm. The target has ring rank \(2r\), whereas a native prime ideal of norm \(p\) has ring rank one.

## The reduction

Start from a full submodule \(L\subseteq R^r\) in the coefficient norm, together with a rational matrix \(U\in K^{r\times r}\) satisfying
\[
                     L=\{x\in R^r:Ux\in R^r\}.                    \tag{1}
\]
Both are computable from the original Gram matrix \(G\) and scalar action \(J\), where \(J^n=-I\) and \(J^tGJ=G\). The coefficient reduction supplies \(L\) and a decoder for its minimizers. For (1), compute \(r\) generators of the finite dual quotient \(L^\#/R^r\) using local generation and ideal CRT. Conjugating their coordinates gives the rows of \(U\). A row and its scalar rotations impose integrality of every coefficient of its product with \(x\). These two preliminary constructions are deterministic and have polynomial bit cost at fixed rank. [Coefficient reduction](COEFFICIENT_REDUCTION.md) · [Construction of the rational checks](DYADIC_GRAPH_LIFT.md)

Choose an integer \(d\ge1\) clearing the power-basis denominators of \(U\), and a feasible integer squared cutoff \(B\ge1\), for instance the squared length of a basis vector of \(L\). The least such \(d\) divides \([R^r:L]\). Put
\[
 \begin{aligned}
 C&=rn, & a&=16C(B+2), & k&=1+a^2, & \Delta&=2aC+C^2,\\
 T&=k(B+\tfrac12), & W&=(1+a+C)\lceil\sqrt T\rceil,\\
 M&=2dW+1, & t_i&=M^{i-1}\quad(1\le i\le r), &
 V&=dW\sum_{i=1}^r t_i .
 \end{aligned}
\]
In particular \(\Delta(B+2)<k/4\). Choose any prime \(p\equiv1\bmod 2n\) with \(p>\max(d,V^n)\), and any primitive \(2n\)-th root \(\omega\in\mathbb F_p\). Round \(pU\) coefficientwise to a nearest integer, defining
\[
                 H=aI+\operatorname{round}(pU),\qquad E=H-aI-pU .
\]
Each multiplication block of \(E\) has operator norm at most its coefficient \(\ell_1\) norm, at most \(n/2\), since the signed shifts are isometries. Consequently \(\|E\|_{\rm op}\le C\). Output the kernel, in variables \(y=(x,e)\in R^r\oplus R^r\), of
\[
                  \sum_{i=1}^r t_i\big(e_i-(Hx)_i\big)(\omega)=0
                  \quad\text{in }\mathbb F_p .                    \tag{2}
\]
The coefficient of the constant term of \(e_1\) is one. Thus the check is onto and gives an integer basis directly. Multiply that pivot's standard basis vector by \(p\), then subtract a lift of each other column's syndrome times the original pivot vector from that column. The resulting basis has determinant of magnitude \(p\). Multiplication by \(\zeta_{2n}\) multiplies the syndrome by \(\omega\), so the kernel is an \(R\)-module.

## Exact recovery through the cutoff

For \(x\in L\), its lift is \(e=(aI+E)x=Hx-pUx\), which is integral and satisfies (2). Cauchy–Schwarz gives
\[
       \big|q(x,e)-kq(x)\big|\le\Delta q(x).                         \tag{3}
\]
If \(q(x)\le B\) this lift has energy strictly below \(T\).

Conversely, take any word in (2) below \(T\). Set \(w=e-(aI+E)x\). Each component has coefficient norm at most \(W\), and
\[
    dw=d(e-Hx)+p(dU)x\in R^r,\qquad
    z=\sum_{i=1}^r t_i\,d w_i\in\mathfrak P=(p,\zeta_{2n}-\omega).
\]
Here \([R:\mathfrak P]=p\) by evaluation. A nonzero \(z\in\mathfrak P\) has \(p\mid |N_{K/\mathbb Q}z|\), while Parseval and the arithmetic–geometric mean inequality give
\[
          |N_{K/\mathbb Q}z|^{1/n}
             \le \left(\frac1n\sum_\tau|\tau z|^2\right)^{1/2}
             =\|z\|\le V<p^{1/n}.
\]
Hence \(z=0\). For each power-basis coefficient this is an integer identity \(\sum_i M^{i-1}u_i=0\) with \(|u_i|\le dW<M/2\). Reduction modulo \(M\) forces \(u_1=0\). Dividing by \(M\) and iterating forces every \(u_i=0\). Therefore \(w=0\), so \(pUx=Hx-e\) and \(dUx\) are both integral. Since \(\gcd(p,d)=1\), (1) gives \(x\in L\). Inequality (3) and \((k-\Delta)(B+1)>T\) imply \(q(x)\le B\).

Projection to \(x\) thus bijects the full target ball of squared energy \(<T\) with the source ball \(q(x)\le B\), including zero. For fixed \(p\), this ball is the same for every primitive \(\omega\). Within the ball, (3) puts each energy within \(k/4\) of the multiple \(kq(x)\). The intervals for successive integer source energies are disjoint and ordered. Every target minimizer consequently projects to a source minimizer, and the target squared minimum \(\nu\) gives \(\mu(L)=\lfloor\nu/k+1/2\rfloor\). The last step of decoding applies the original coefficient reduction to the projected vector. The same argument rules out a zero scalar multiplier in (2), which would admit a word of energy one although every nonzero lift has energy at least \(k-\Delta>1\).

## Finding the prime and bounding the bits

Take \(X\) to be the first power of two strictly larger than \(\max(d,V^n,2^{4n})\), so \(2n\le\log X\) for natural logarithms. For all sufficiently large \(X\), Siegel–Walfisz applied at \(X\) and \(2X\) gives \(\gg X/(\varphi(2n)\log X)\) primes in \([X,2X]\) congruent to one modulo \(2n\). Uniform sampling inside that progression therefore succeeds with probability \(\gg1/\log X\) per trial. Test primality exactly. Interleave these random trials with the deterministic scan of the same progression starting at \(X\) and continuing upwards. This also terminates for the finitely many small \((n,X)\), by Dirichlet's theorem. For all sufficiently large \(X\) the scan reaches a prime by \(2X\), and the remaining finitely many input pairs add an absolute constant to the bit bound. The algorithm uses no threshold constant from Siegel–Walfisz. [Koukoulopoulos, *The Distribution of Prime Numbers*, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129) · [Agrawal, Kayal and Saxena, *PRIMES is in P*](https://annals.math.princeton.edu/2004/160-2/p12)

For a uniform \(g\in\mathbb F_p^\times\), \(\omega=g^{(p-1)/(2n)}\) is uniform in the subgroup of order \(2n\). Test \(\omega^n=-1\), which certifies exact order \(2n\) and succeeds with probability \(1/2\). Thus neither \(p-1\) nor a source ideal needs to be factored. From \(W=O(C^2(B+2)^{5/2})\) and \(\sum t_i\le rM^{r-1}\) we get
\[
       \log p=O_r\!\left(n[\log(2d)+\log(2rn)+\log(B+2)]\right).
\]
The rounded entries of \(H\) add \(O(\log p+\log a)\) bits to the coefficient size of \(U\). Evaluations and the integer basis construction use polynomially many bit operations. Every accepted prime and root is verified. The expected running time concerns producing the single target instance.

## Relation to prior reductions and an exact replay

Paz and Schnorr had already reduced ordinary shortest-vector and successive-minima problems to one modular equation. The extra constraints in (2) are the dyadic shift, the unchanged conductor, and a single shared evaluation root across all tracks. [Paz and Schnorr, ICALP 1987](https://doi.org/10.1007/3-540-18088-5_33) · [Normal-form comparison](ONE_CHECK_NORMAL_FORM_PRIOR_ART.md)

The power-of-two graph reduction uses \(r\) checks in the full ring \(R/QR\). The digit-graph version already uses geometric progressions in an integer residue ring, with \(r\) output equations and a modulus of the special form \((m^n+1)/2\). Equation (2) combines all rows into one degree-one residue field; its proof uses the prime ideal norm bound and an ordinary integer coefficient bound on each mixed-radix digit. For ordinary integer lattices, Eldar and Shor studied prime-determinant systematic normal form with an unrestricted row. Their displayed prime-rounding step assumes a nearby prime at a prescribed determinant. The prime here may be chosen anywhere in a dyadic interval above the explicit threshold, while the geometric layout is maintained. [Dyadic graph lift](DYADIC_GRAPH_LIFT.md) · [Power-digit graph reduction](manuscript/src/dyadic-decoding/digit-graph.tex) · [Eldar and Shor, §4, equation (20)](https://arxiv.org/pdf/1604.07800#page=10)

The replay enumerates each source coefficient box directly, tests (1), constructs the target solely from its single prime-field row, and independently enumerates its complete ball using rational quadratic completion and integer square roots. Every equality below compares actual signed vectors. In the equal-minima example the rounding separates two input orbits, illustrating why the guarantee concerns each returned witness. Run \(\texttt{gp -q -f experiments/single_split_syndrome.gp}\) from the repository root. [Exact PARI/GP replay](../code/experiments/single_split_syndrome.gp)

| Source | \(n,r\) | Source index | Prime bits | \(B\) | Nonzero words in each ball | Source minimum (count) | Target minimum (count) |
|---|---|---:|---:|---:|---:|---:|---:|
| Two mixed Gaussian checks | \(2,2\) | 65 | 113 | 12 | 8 | 5 (4) | 4,010,502 (4) |
| Two equal Gaussian ideals | \(2,2\) | 25 | 90 | 6 | 8 | 5 (8) | 1,308,678 (4) |
| \((2-\zeta_8)R\) | \(4,1\) | 17 | 99 | 8 | 24 | 5 (8) | 2,051,848 (8) |
