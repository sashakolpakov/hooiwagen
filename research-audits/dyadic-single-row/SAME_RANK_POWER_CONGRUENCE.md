# One scalar power congruence at the original marked rank

Alexander Kolpakov

For fixed \(r\) there is a deterministic polynomial-bit search reduction from exact shortest vector in a positive rational dyadic marked module of rank \(r\) to the following ordinary coefficient problem at the **same degree and rank**. Given a binary odd modulus \(Q\), units \(c_1,\ldots,c_r,\xi\bmod Q\) with \(\xi^n=-1\bmod Q\), return a shortest nonzero integral solution of
\[
             \sum_{j=1}^r c_j z_j(\xi)=0\bmod Q,\qquad
             \deg z_j<n,\qquad q_0(z)=\sum_{j,i}z_{ji}^2.               \tag{1}
\]
Every prime divisor of \(Q\) is \(1\bmod 2n\). For unary input, (1) is the shortest relation in the dual of a Korobov lattice rule, with the multiplier constrained to have exact order \(2n\) at every prime divisor. The spectral test for lattice rules already uses this dual shortest-vector objective. [Korobov rules and spectral test](https://www.iro.umontreal.ca/~lecuyer/myftp/papers/mcqmc10-plenary.pdf)

## Transport in the primal direction

The same-rank coefficient reduction first gives a full integral \(R_n\)-submodule \(L\subset\mathbb Z^{rn}\), an integral upper bound \(B\ge\mu(L)\) and a decoder for any of its shortest words. This includes nonfree inputs. In the standard Euclidean dot product set \(d=[\mathbb Z^{rn}:L]\), \(C=dL^\#\). The latter is integral and stable under the signed shift, since the shift acts isometrically. Compute its basis by rational inversion. [Coefficient reduction](../../COEFFICIENT_REDUCTION.md)

Apply the all-coordinate-unit cyclic pencil to **\(C\)**. It constructs \(F=sI+W\), \(R_n\)-linear over the rationals, such that
\[
 V=F^{-1}C=\mathbb Z^{rn}+\mathbb Z u/Q,\qquad u_{ji}=c_j\xi^i\bmod Q .
\]
The pencil's exceptional primes and right and left cyclic vectors are determined before the final scale. On its deterministic progression take \(s\) large enough to satisfy its original lower bounds and \(\|W\|_{\rm op}/s\le\rho=1/(100(B+1))\), using an integral upper bound on the norm. This costs polynomially many bits. All entries of \(u\) are units. The dyadic degree and oddness give exact order \(2n\) modulo every prime factor from \(\xi^n=-1\). [Cyclic pencil](SAME_RANK_CYCLIC_CUBE.md) · [Simultaneous coordinate units](POLYNOMIAL_BIT_PATH_CHARTS.md#a-single-path-for-the-all-input-reduction)

Take duals of the identity for \(V\). Its dual is exactly the kernel \(H\) of (1), and the two descriptions give
\[
 H=F^{\mathsf T}C^\#=d^{-1}F^{\mathsf T}L .
\]
The map commutes with the mark since \(F\) commutes with the orthogonal signed shift and its inverse. For all \(x\in L\), the squared norm of its image multiplied by \((d/s)^2\) lies in \([(1-\rho)^2 q_0(x),(1+\rho)^2 q_0(x)]\). The grade interval for \(\mu(L)\) is strictly below the one for \(\mu(L)+1\) and is within one half of \(\mu(L)\), since \(\mu(L)\le B\). Thus each minimizing relation \(z\) pulls back to a shortest source word by \(dF^{-\mathsf T}z\) and the coefficient decoder. Rounding \((d/s)^2\mu(H)\) gives the coefficient source grade. Some source ties can separate.

Conversely a basis for (1) and the conjugated mark are computable by integer normal form. Multiplication by \(X\) multiplies the syndrome by \(\xi\). Thus exact search in (1) is equivalent to the fixed-rank marked search at polynomial overhead. The earlier single-prime hyperplane construction used two output tracks per source track. The present construction permits a composite modulus. [Single-prime construction](../../SINGLE_SPLIT_SYNDROME_REDUCTION.md)

## Information in proper coordinate projections

In any ordering write \(w_i\) for its unit syndrome coefficients, numbered from zero. A basis of the kernel is \(Qe_0\) together with \(e_i-a_i e_{i-1}\) for \(1\le i<rn\), where \(a_i=w_i/w_{i-1}\bmod Q\) is an integer representative. Every column satisfies (1) and the triangular determinant has absolute value \(Q\), the full index. Every proper coordinate projection of \(H\) is the entire integer coordinate lattice on that projection. One omitted unit coefficient can realize any residue. This remains true after coordinate pins for assignments agreeing with the pins whenever the scope and pins together omit a coordinate. These properties hold on the compiled outputs of every marked source.

In the unary case \(H=(Q,X-\xi)\), using any integer lift of \(\xi\). Even at prime modulus with \(O(n)\) bits and squared minimum of order \(n\), affordable local assignments can survive all affordable-atom integer affine-hull closures of sublinear order at the last empty grade. Computing a globally shortest power relation with binary \(Q\) remains the exact optimization task. [Affine closure at the first grade](../lee-local-density/MARGINAL_AFFINE_HULL_CLOSURE.md)

## From a scalar grade back to a word

A scalar **threshold** routine for (1) also suffices for the original fixed-rank search. First apply the existing marked search-to-value reduction. For each requested integral marked value, apply the coefficient reduction, then this construction to its coefficient lattice. Binary search the kernel grade using a written basis word for an upper bound. Rounding first by \((d/s)^2\) recovers the exact coefficient grade. In the coefficient reduction its squared scale, denoted \(d_0^2\) here, gives relative squared error at most \(1/(4U+4)\) for a source grade at most the written upper bound \(U\). Rounding the coefficient grade divided by \(d_0^2\) therefore recovers the requested integral marked value. Each search uses polynomially many bits and threshold queries.

The deterministic marked reduction uses at most \(\log_2 n\) value calls with degree at most \(n\), ring rank at most \(\max(2,r)\), and polynomial total bit overhead. Its same-field alternative uses polynomially many calls of ring rank at most \(r\) and quantum integer factoring in polynomial time. In particular a bounded-error **unary** threshold algorithm for the constrained Korobov spectral test gives bounded-error unary marked search with polynomial bit overhead and amplification. This conclusion uses the same-field alternative for unary inputs. The oracle must handle arbitrary binary \(Q\). [Invariant value-to-search reductions](../../INVARIANT_SEARCH_TO_VALUE.md)

## Modulus two, coefficient sparsity, and rotations

Binary in (1) describes the encoding of the odd integer \(Q\). For a genuine modulus-two check matrix \(A\) in the coefficient metric, write \(C=\ker_{\mathbb F_2} A\) and \(L=\{x\in\mathbb Z^D:x\bmod 2\in C\}\). Then
\[
                   \mu(L)=\min(4,d_{\min}(C)),
\]
where \(d_{\min}(\{0\})=\infty\). The all-even part contains \(2e_1\). Every other word pays at least one per odd coordinate, and each binary codeword has a zero-one lift attaining its Hamming weight. Zero columns, duplicate columns, and three distinct columns with zero sum detect weights one, two, and three. If all three tests fail, return \(2e_1\). Thus integer SVP for this metric takes polynomial time even when determining the binary minimum distance above four is hard. Binary elimination gives a basis of \(C\); its systematic lifts can have squared norm greater than two. For example, \(A=[I_3\mid\mathbf1]\) gives \(C=\{0000,1111\}\) and \(\mu(L)=4\). [General binary minimum distance, Vardy](https://doi.org/10.1145/258533.258559)

For the odd-modulus kernel \(H\) of (1), the inclusion \(Q\mathbb Z^D\subset H\) gives \(H\bmod 2^j=(\mathbb Z/2^j)^D\) at every precision, because \(Q\) is a unit modulo \(2^j\). These reductions alone put no restrictions on the low coefficient bits. For \(r=1,\ Q=2^n+1,\ \xi=2\), the shortest squared length is five for every dyadic \(n\ge2\). The signed binary sum of a nonzero ternary word has absolute value between one and \(2^n-1\) by its largest power of two. A word of cost at most four that uses a coefficient of magnitude two must be a single \(\pm2X^i\), which also has nonzero syndrome. The word \(X-2\) attains five. By comparison, the constant relation \(Q\) has the least polynomial degree and the least number of nonzero coefficients. Both criteria discard coefficient magnitude. [Polynomial approximant bases and shifted degree](https://perso.ens-lyon.fr/gilles.villard/BIBLIOGRAPHIE/PDF/fastappb.pdf)

There is an integer support search with a binary-height guarantee. For each support \(S\) of size \(k\), retain its \(k\) columns, construct its full-rank integral congruence lattice, and solve ordinary exact SVP in dimension \(k\). This optimizes all integer amplitudes together in \(2^{O(k)}\operatorname{poly}(\beta,D)\) time per support. For \(1\le k\le D=rn\), supersets cover words of smaller support too. Multiplication by \(X\) is a common signed rotation of the tracks, so one occupied coefficient can always be moved to index zero in its track. At most \(r\binom{D-1}{k-1}\) supports suffice. This gives the requested bound for \(k=O(\log n)\) whenever some first word has such a support. The ordinary dimension after identifying rotations remains \(rn\). Savings in sieve time or memory depend on the algorithm. [Exact lattice algorithm](https://doi.org/10.1137/100811970) · [Ideal sieving with rotations](https://eprint.iacr.org/2011/458)

There are explicit unary inputs where every shortest word has support \(n\) and \(n-1\) odd coefficients. Take \(s=8n+1,\ S_n=1+X+\cdots+X^{n-1},\ b=s+S_n\). In the dyadic ring \((1-X)b=(s+2)-sX\), so
\[
 Q=N(b)=((s+2)^n+s^n)/2,\qquad \xi=(s+2)s^{-1}\pmod Q .
\]
The norm follows by multiplication over conjugates and \(N(1-X)=2\). Here \(Q\) is odd, \(\gcd(s,Q)=1,\ \xi^n=-1\), and \(1-\xi=-2s^{-1}\) is a unit modulo \(Q\). Thus \(b(\xi)=0\), and equal index \(Q\) makes the kernel exactly \(bR_n\). Multiplication by \(S_n\) has operator norm at most \(n\), by the triangle inequality for signed shifts. For every coefficient word \(z\) other than zero and signed monomials,
\[
 q_0(bz)\ge 2(s-n)^2>(s+1)^2+n-1=q_0(b).
\]
Hence the signed rotations of \(b\) comprise the entire first shell. The modulus has \(O(n\log n)\) bits. The displayed generator solves this family directly. Its first shell shows that sparse-support search needs a coverage argument even after all rotations are taken into account.
