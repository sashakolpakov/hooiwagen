# What scalar-equivariant isometries can make sparse

There are polynomial-bit, ring-rank-one SVP inputs for which every shortest vector still needs \(\Omega(n/\log n)\) nonzero real coefficients after any scalar-equivariant isometric embedding into signed negacyclic coefficient registers. The choice of embedding may depend on the prime, the root and even the vector. A separate bound applies to pure tensor powers of arbitrary order. Both statements concern sparsity of a physical coefficient vector.

## A prime divides the norm of the autocorrelation

Take \(n\ge4\) a power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(K=\mathbb Q(\zeta_{2n})\), and \(J\) multiplication by \(X\). Choose a prime \(p\in[2^{n/4},2^{1+n/4})\), \(p\equiv1\bmod 2n\), and any element \(\omega\) of order \(2n\bmod p\). Put \(I_\omega=\{f:f(\omega)=0\bmod p\}\). With \(B=n/4+1\), the \(2^B>p\) binary words on the first \(B\) positions give two equal evaluations. Their difference proves \(\mu(I_\omega)\le B\).

Allow any number of orthogonal copies. For \(0\ne z=(f_l)_l\in I_\omega^{\oplus k}\) of squared energy at most \(B\), put
\[
         A=\sum_l f_l\bar f_l\in R,\qquad
         A_j=\langle z,J^jz\rangle,\quad 0\le j<n .
\]
Here \(A_j\) is the coefficient of \(X^j\) in \(A\), by taking the constant coefficient of \(X^{-j}A\). In particular the \(A_j\) are integers of absolute value at most \(B\). Each embedding evaluates \(A\) to a strictly positive real number. Its mean over embeddings is \(\|z\|^2\). By AM–GM and reduction at \(\omega\),
\[
            0<N_{K/\mathbb Q}(A)\le B^n,\qquad p\mid N_{K/\mathbb Q}(A).
\]
The divisibility follows since multiplication by \(A\) is singular on \(R/pR\). Consequently a fixed profile can occur for at most \(4\log_2 B\) distinct primes in the interval. This bound includes all choices of \(\omega\) at once.

## Counting sparse outputs without choosing an embedding

Let a real linear isometry \(T\) intertwine \(J\) with an orthogonal signed permutation \(J'\) which acts in signed cycles of length \(n\), with negacyclic wrap. A positive scalar similarity can first be normalized. Let \(y=Tz\). Then
\[
              \langle y,(J')^j y\rangle=A_j .
\]
Suppose \(y\) has at most \(s\ge1\) nonzero coefficients. Keep only the occupied cycles and relabel them into \(s\) standard cycles. Sign changes within each cycle put its wrap in the standard position. These operations preserve the correlations. Thus the number of possible supports to consider is at most \(\sum_{h=0}^s\binom{ns}{h}\), regardless of the initial number of output registers.

On each support two outputs \(y,y'\) of norm at most \(\sqrt B\) satisfy
\[
 |\langle y,(J')^j y\rangle-\langle y',(J')^j y'\rangle|
 \le 2\sqrt B\,\|y-y'\|.
\]
Choose one representative of each integral profile attained on this support. Distinct representatives have distance at least \(1/(2\sqrt B)\). Disjoint open balls of radius \(1/(4\sqrt B)\) inside the enlarged support ball give at most \((1+4B)^s\) profiles. Thus the number of primes admitting **any** such short vector and embedding is at most
\[
        4\log_2 B\ (1+4B)^s \sum_{h=0}^s\binom{ns}{h}.              \tag{1}
\]

For example take \(s=\lfloor n/(64\log_2 n)\rfloor\). For large \(n\), the logarithm to base two of (1) is at most \(n/8\), using \(s\le n\), \(B\le n\), and \(\sum_{h\le s}\binom{ns}{h}\le(s+1)(ns)^s\). The interval contains \(\gg 2^{n/4}/n^2\) primes in this progression by Siegel–Walfisz, since \(2n=O(\log(2^{n/4}))\). Except for a proportion \(O(n^2 2^{-n/8})\), every nonzero input of squared energy at most \(B\), including every minimum, requires more than \(s\) output coefficients. [Prime family and input bases](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum) · [Siegel–Walfisz, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

Coefficient scalar extension from \(R_n\) to \(R_N\) with \(n\mid N\) is included. In the power basis \(I_\omega R_N\) is an orthogonal sum of \(N/n\) copies of \(I_\omega\). The original scalar acts by \(X_N^{N/n}\) on signed \(n\)-cycles. This also explains why (1) is uniform in the extension degree and the number of copies. For complex output amplitudes, split each occupied coefficient into its real and imaginary parts in two copies of the signed permutation representation. This costs at most a factor two in support.

## The actual graph lift preserves the profile to rounding precision

Apply the dyadic graph construction directly to the native ideal with its coefficient metric and threshold \(B=n/4+1\). Every graph minimum has the form \((f,(aI+E)f)\), where \(f\) is an original minimum, \(\|E\|_{\mathrm{op}}\le C\), and \(a\ge16C(B+2)\). Write \(K_0=1+a^2\), and normalize the graph word to \(y=(f,(aI+E)f)/\sqrt{K_0}\). The comparison word \(z=(f,af)/\sqrt{K_0}\) is an equivariant isometric copy of \(f\). Thus
\[
 \|y-z\|\le\eta=C\sqrt{B/K_0}\le \frac1{16\sqrt B},
 \qquad
 |\langle y,J^j y\rangle-A_j|\le \eta(2\sqrt B+\eta)<\tfrac14 .
\]
In particular the density conclusion persists **after the graph lift**. Under any further scalar-equivariant similarities, normalize by their known scales. Two outputs inducing different rounded profiles have a correlation difference greater than \(1/2\) somewhere. Their norms are at most \(2\sqrt B\), so their distance is at least \(1/(8\sqrt B)\). The packing factor \((1+32B)^s\) replaces \((1+4B)^s\) in (1), with the same asymptotic result. The integral profile and its prime divisor still come from the original \(f\). This applies to the minimizing graph words supplied by the lift; the comparison does not assume the lift itself is an isometry. [Graph threshold and witness proof](DYADIC_GRAPH_LIFT.md)

## Tensor powers with diagonal scalar action

For a pure real tensor \(z^{\otimes h}\) and \(J_h=J^{\otimes h}\),
\[
              \langle z^{\otimes h},J_h^j z^{\otimes h}\rangle=A_j^h .
\]
The set of its nonzero lags is independent of \(h\ge1\). Multiplying the tensor by a nonzero normalization factor also preserves that set.

First count profiles \(A\) with at most \(b\) nonzero lags directly. There are at most \(\sum_{j\le b}\binom nj(2B)^j\) such integer profiles. The same norm-divisor bound, with \(b=\lfloor n/(64\log_2 n)\rfloor\), shows that except for an exponentially small proportion of primes, **every** eligible \(z\) has more than \(b\) nonzero lags. Now consider an equivariant isometry on the tensor and an output with \(s\) nonzero coefficients in signed \(n\)-cycles. The zero lag and the differences of distinct occupied positions in a common cycle give at most \(1+s(s-1)\) nonzero lags. This estimate also holds for even \(h\), whose diagonal action has positive wrap. Therefore
\[
          1+s(s-1)>b,\qquad s=\Omega\!\left(\sqrt{n/\log n}\right)
\]
**simultaneously for all tensor orders**. If the scalar acts on just one tensor factor, the normalized tensor \(z^{\otimes h}/\|z\|^{h-1}\) has correlations \(A_j\) themselves and the stronger bound (1) applies. These arguments use the specified scalar action and its signed-cycle output representation.

At a fixed odd order \(h\) one can also use integer profile packing directly. The diagonal tensor has squared energy at most \(B^h\), and the map \(A_j\mapsto A_j^h\) is injective on the original real correlations. Replacing \(B\) by \(B^h\) in the packing count while keeping the original norm-divisor bound gives \(s=\Omega(n/(h\log n))\) for typical primes. No copy cost or state preparation assumption enters these geometric bounds. Distinct Galois twists on different factors give products \(\prod_l A_{u_lj}\) with signed indices, whose nonzero sets can shrink by intersection. That case requires its own search and recovery analysis.

## Consequence for block search

If blocks contain \(m\) coefficient positions in each of \(r'\) rows, \(k\) occupied blocks use at most \(r'mk\) coefficients. For the single-copy isometric construction, (1) forces \(r'mk=\Omega(n/\log n)\) on the indicated rank-one family. Increasing the extension degree or selecting the frame after seeing \(\omega\) does not remove this obstruction to low-dimensional support enumeration. A quantum algorithm that processes dense amplitudes, changes the scalar action, or combines measurement branches need not produce such a sparse representative. Its success and resource bounds are separate questions. [Positive support solver](BLOCK_SUPPORT_SEARCH.md)

Lean establishes preservation of correlations, the separation used in packing, the finite signed-register bound on the number of nonzero lags, and the tensor correlation power identity. The packing, prime count and application to graph minima are mathematical proofs. [Lean](../formalization/OrbitProfileRigidity.lean)
